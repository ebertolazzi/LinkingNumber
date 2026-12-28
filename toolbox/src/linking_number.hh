/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  LK : Linking Number                                                     |
 |                                                                          |
 |  file          : linking_number.hh                                       |
 |  authors       : Enrico Bertolazzi                                       |
 |  affiliations  :                                                         |
 |                                                                          |
 |      Department of Industrial Engineering                                |
 |      University of Trento                                                |
 |      Via Sommarive 9, I-38123, Povo, Trento                              |
 |      email : enrico.bertolazzi@unitn.it                                  |
 |                                                                          |
\*--------------------------------------------------------------------------*/

///
/// \file linking_number.hh
/// \brief Certified linking number and writhe of closed polygonal curves.
///
/// The algorithm is described in E. Bertolazzi, R. Ghiloni, R. Specogna,
/// "Efficient computation of Linking number with certification",
/// arXiv:1912.13121.  Every angle contribution carries a rigorous bound of
/// its floating point error, so a result is *certified* when the final
/// accumulated error is smaller than one half.
///
/// Bounds apply to the stored coordinates and require binary rounding to
/// nearest, no contraction or reassociation and no harmful underflow or
/// overflow. The writhe also assumes the accuracy stated in writhe().
/// Requires C++20.
///

#pragma once

#ifndef LINKING_NUMBER_HH
#define LINKING_NUMBER_HH

#include <algorithm>
#include <array>
#include <atomic>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cmath>
#include <limits>
#include <ostream>
#include <ranges>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <vector>

#if !defined(__cplusplus) || __cplusplus < 202002L
  #if !defined(_MSVC_LANG) || _MSVC_LANG < 202002L
    #error "linking_number.hh requires C++20"
  #endif
#endif

namespace LK {

  /// Exception thrown on every failure (bad argument, curve index out of range,
  /// segments too close or intersecting, result not certified, ...).
  class Error : public std::runtime_error {
  public:
    using std::runtime_error::runtime_error;
  };

  /// Three dimensional vector `{x,y,z}` with floating point components.
  /// \tparam T floating point type (`float`, `double` or `long double`)
  template <std::floating_point T>
  using Vec3 = std::array<T,3>;

  /// A type with members `x`, `y` and `z` convertible to `T`.
  /// \tparam P candidate point type
  /// \tparam T scalar type of the coordinates
  template <typename P, typename T>
  concept PointLike = requires( P const & p ) {
    { p.x } -> std::convertible_to<T>;
    { p.y } -> std::convertible_to<T>;
    { p.z } -> std::convertible_to<T>;
  };

  /// An input range whose elements satisfy `PointLike<T>`.
  /// \tparam R candidate range type
  /// \tparam T scalar type of the coordinates
  template <typename R, typename T>
  concept PointRange =
    std::ranges::input_range<R> &&
    PointLike<std::ranges::range_value_t<R>,T>;

  namespace detail {
    /// Step toward positive infinity for an upper bound in the estimator.
    /// \param[in] x rounded result of an elementary operation
    /// \return the successor of x
    template <std::floating_point T>
    inline T up( T x ) noexcept {
      return std::nextafter( x, std::numeric_limits<T>::infinity() );
    }

    /// Step toward negative infinity for a lower bound in the estimator.
    /// \param[in] x rounded result of an elementary operation
    /// \return the predecessor of x
    template <std::floating_point T>
    inline T down( T x ) noexcept {
      return std::nextafter( x, -std::numeric_limits<T>::infinity() );
    }

    /// Convert a non negative floating point value to `std::uint64_t`,
    /// saturating at the largest representable value instead of invoking the
    /// undefined behaviour of an out of range float to integer conversion.
    /// \tparam T floating point type
    /// \param[in] v value to convert (assumed non negative)
    /// \return `static_cast<std::uint64_t>(v)` if \f$ v < 2^{64} \f$,
    ///         `std::numeric_limits<std::uint64_t>::max()` otherwise
    template <std::floating_point T>
    constexpr std::uint64_t
    to_u64_saturated( T v ) noexcept {
      // 2^64 as T (exactly representable)
      constexpr T two64 = T(4294967296.0) * T(4294967296.0);
      return v >= two64
        ? std::numeric_limits<std::uint64_t>::max()
        : static_cast<std::uint64_t>(v);
    }

    /// Floor of \f$ \pi/(2u) = \pi\,2^{p-1} \f$, with \f$ u=2^{-p} \f$ the unit
    /// roundoff of `T` (\f$ p \f$ = `std::numeric_limits<T>::digits`), computed
    /// exactly from \f$ \lfloor\pi\,2^{62}\rfloor \f$ and saturated at the
    /// largest `std::uint64_t` when it does not fit (\f$ p\ge 64 \f$).
    /// This is the constant \f$ I_{\max} \f$ of the paper.
    /// \tparam T floating point type (radix 2)
    /// \return \f$ \lfloor\pi/(2u)\rfloor \f$ or `std::numeric_limits<std::uint64_t>::max()`
    template <std::floating_point T>
    constexpr std::uint64_t
    floor_half_pi_over_u() noexcept {
      static_assert( std::numeric_limits<T>::radix == 2 );
      // floor(pi*2^62), checked against a 60 digit value of pi
      constexpr std::uint64_t pi_2_62 = 14488038916154245684ULL;
      constexpr int p = std::numeric_limits<T>::digits;
      if constexpr ( p >= 64 ) return std::numeric_limits<std::uint64_t>::max();
      else                     return pi_2_62 >> (63-p);
    }

    /// Sum of the squares \f$ (a^2+b^2)+c^2 \f$ of the components of `v`
    /// scaled by \f$ 2^{-k} \f$ (evaluated left to right, one rounding per
    /// operation).  `k=0` and no scaling when the plain evaluation cannot
    /// overflow nor lose accuracy by underflow; otherwise the (exact) power of
    /// 2 scaling brings the largest component in \f$ [1/2,1) \f$.  Rounding
    /// being invariant under power of 2 scalings, the result carries exactly
    /// the rounding errors of the formula analysed in the paper.
    /// \tparam T floating point type
    /// \param[in]  v the vector
    /// \param[out] k exponent of the scaling
    /// \return the scaled sum of squares; NaN or infinite if `v` has a
    ///         non finite component
    template <std::floating_point T>
    inline T
    sumsq3( Vec3<T> const & v, int & k ) noexcept {
      k = 0;
      T s = v[0]*v[0] + v[1]*v[1] + v[2]*v[2];
      // below `lo` the underflow of a square could matter at the level of u
      constexpr T lo = std::numeric_limits<T>::min() / std::numeric_limits<T>::epsilon();
      if ( s >= lo && s <= std::numeric_limits<T>::max() ) return s;
      if ( !( std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]) ) ) return s;
      T const m = std::max( { std::abs(v[0]), std::abs(v[1]), std::abs(v[2]) } );
      if ( m == 0 ) return 0;
      (void) std::frexp( m, &k );
      T const a = std::ldexp( v[0], -k );
      T const b = std::ldexp( v[1], -k );
      T const c = std::ldexp( v[2], -k );
      return a*a + b*b + c*c;
    }

    /// Normalize `v` as in step 4 of `buildAngle` of the paper,
    /// \f$ \mathbf{v}\leftarrow \mathrm{fl}(\mathbf{v}/d) \f$ with
    /// \f$ d=\mathrm{fl}(\sqrt{\mathrm{fl}(a^2+b^2+c^2)}) \f$ (Lemma A.5),
    /// without spurious overflow or underflow.
    /// \tparam T floating point type
    /// \param[in,out] v the vector, left unchanged if it is the null vector
    ///                  (`Angle::build` rejects null directions)
    template <std::floating_point T>
    inline void
    normalize3( Vec3<T> & v ) noexcept {
      int k;
      T const s = sumsq3( v, k );
      if ( s == 0 ) return;
      T const d = std::sqrt( s );
      if ( k != 0 ) for ( T & c : v ) c = std::ldexp( c, -k );
      for ( T & c : v ) c /= d;
    }

    /// Scale the vector \f$ (x,y) \f$ by a common (positive) power of 2, so that
    /// the component of largest magnitude gets a mantissa in \f$ [1/2,1) \f$
    /// (sign kept): this avoids overflow and underflow in long accumulations
    /// without changing the direction of the vector.  When one component is
    /// exactly zero the other one is normalised on its own.
    /// \tparam T floating point type
    /// \param[in,out] x first component
    /// \param[in,out] y second component
    template <std::floating_point T>
    inline void
    scale( T & x, T & y ) {
      int ex, ey;
      // `frexp` returns the exponent 0 for a zero argument, which would leave
      // the other component un-normalised when its exponent is negative
      if ( y == 0 && x != 0 ) { x = std::frexp( x, &ex ); return; }
      if ( x == 0 && y != 0 ) { y = std::frexp( y, &ey ); return; }
      T   mx  = std::frexp( x, &ex );
      T   my  = std::frexp( y, &ey );
      int mxy = std::max( ex, ey );
      x = std::ldexp( mx, ex-mxy );
      y = std::ldexp( my, ey-mxy );
    }
  }

  /// Constants used in the error certification, those of the paper
  /// (E. Bertolazzi, R. Ghiloni, R. Specogna, arXiv:1912.13121, Appendix A and
  /// procedures `buildAngle`, `link`, `writhe`).
  ///
  /// \par Units of the tolerances
  /// All the error quantities of the code are expressed, as in the paper, in
  /// units of the unit roundoff \f$ u = \f$ `std::numeric_limits<T>::epsilon()/2`
  /// \f$ = 2^{-p} \f$ of the floating point type `T` (\f$ u=2^{-53} \f$ for
  /// `double`, \f$ 2^{-24} \f$ for `float`).  A bound \f$ c\,u \f$ is stored as
  /// the number \f$ c \f$; the error bound returned by `BigAngle::getError()`
  /// encloses \f$ (I+R)\,u \f$ from above.  The analysis of the paper holds when the norms are
  /// evaluated as \f$ \mathrm{fl}(\sqrt{\mathrm{fl}(a^2+b^2+c^2)}) \f$ (Lemma A.5,
  /// `norm3` and `detail::normalize3`) and without fused multiply-add
  /// contraction (the library is built with `-ffp-contract=off`).
  /// \tparam T floating point type
  template <std::floating_point T>
  struct Constants {
    static_assert( std::numeric_limits<T>::radix == 2 && std::numeric_limits<T>::digits >= 24 );
    // C++20 nextafter is not constexpr. Form each decimal as a quotient
    // of exact integers and step up by one ulp (2^k u on [2^(k-1),2^k)).
    /// unit roundoff \f$ u = 2^{-p} \f$ (half of the machine epsilon)
    static constexpr T u_round = std::numeric_limits<T>::epsilon() / 2;
    /// error of the sum of two angle triples, \f$ 2.829\,u \f$ (Lemma A.4);
    /// rounded outwards
    static constexpr T c_sum   = T(2829)/1000 + 4*u_round;
    /// threshold \f$ \tau_x = 50.03\,u \f$ on the x-coordinate
    /// (Lemma A.7, branch cut guard of `buildAngle`)
    static constexpr T tau_x   = (T(5003)/100 + 64*u_round) * u_round;
    /// threshold \f$ \tau_y = 22.35\,u \f$ on the y-coordinate
    /// (Lemma A.8, branch cut guard of `buildAngle`)
    static constexpr T tau_y   = (T(2235)/100 + 32*u_round) * u_round;
    /// \f$ \delta' = 54.80\,(1+2.001\,u) \f$ (Lemma A.9), the radius of the
    /// neighbourhood of \f$ (x_i,y_i) \f$ in units of \f$ u \f$; `buildAngle`
    /// requires \f$ \min\{R,R'\} > \delta' u \f$
    static constexpr T delta_p = (T(548)/10 + 64*u_round)
                               * ( (1 + (T(2001)/1000 + 4*u_round)*u_round) + 2*u_round )
                               + 64*u_round;
    /// maximum value of the integer part of the accumulated error,
    /// \f$ I_{\max} = \lfloor \pi/(2u) \rfloor \f$ (procedure `link`): the
    /// computation is certified only while \f$ I < I_{\max} \f$, i.e. while
    /// the error bound is smaller than \f$ \pi/2 \f$ (saturated to the
    /// `std::uint64_t` range)
    static constexpr std::uint64_t I_max = detail::floor_half_pi_over_u<T>();
  };

  /*\
   |               _     _____ ____
   |   _ __  _ __ | |_  |___ /|  _ \
   |  | '_ \| '_ \| __|   |_ \| | | |
   |  | |_) | | | | |_   ___) | |_| |
   |  | .__/|_| |_|\__| |____/|____/
   |  |_|
  \*/

  /// Euclidean norm of a 3D vector, computed as in Lemma A.5 of the paper,
  /// \f$ \mathrm{fl}(\sqrt{\mathrm{fl}(a^2+b^2+c^2)}) \f$ (sum of squares from
  /// left to right), so that its relative error is at most
  /// \f$ 2.501\,u \f$ (Corollary A.2).  No spurious overflow or underflow: when
  /// the plain formula is not safe the components are first scaled by an exact
  /// power of 2.
  /// \tparam T floating point type
  /// \param[in] v the vector
  /// \return \f$ \|\mathbf{v}\|_2 \f$ (NaN if a component is NaN, infinite if
  ///         a component is infinite or the norm overflows)
  template <std::floating_point T>
  [[nodiscard]] inline T
  norm3( Vec3<T> const & v ) noexcept {
    int k;
    T const r = std::sqrt( detail::sumsq3( v, k ) );
    return k == 0 ? r : std::ldexp( r, k );
  }

  /// Scalar product of two 3D vectors.
  /// \tparam T floating point type
  /// \param[in] a first vector
  /// \param[in] b second vector
  /// \return \f$ \mathbf{a}\cdot\mathbf{b} \f$
  template <std::floating_point T>
  [[nodiscard]] constexpr T
  dot3( Vec3<T> const & a, Vec3<T> const & b ) noexcept
  { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }

  /// Euclidean distance of two points, computed with `std::hypot` (utility
  /// function, not used by the certified algorithm).
  /// \tparam T floating point type
  /// \param[in] a first point
  /// \param[in] b second point
  /// \return \f$ \|\mathbf{a}-\mathbf{b}\|_2 \f$
  template <std::floating_point T>
  [[nodiscard]] inline T
  dist3( Vec3<T> const & a, Vec3<T> const & b ) noexcept
  { return std::hypot( std::hypot(a[0]-b[0],a[1]-b[1]), a[2]-b[2] ); }

  /// Cross product of two 3D vectors, stored in `c`.
  /// \tparam T floating point type
  /// \param[in]  a first vector
  /// \param[in]  b second vector
  /// \param[out] c the vector \f$ \mathbf{a}\times\mathbf{b} \f$
  ///              (must not alias `a` or `b`)
  template <std::floating_point T>
  constexpr void
  cross( Vec3<T> const & a, Vec3<T> const & b, Vec3<T> & c ) noexcept {
    c[0] = a[1]*b[2] - a[2]*b[1];
    c[1] = a[2]*b[0] - a[0]*b[2];
    c[2] = a[0]*b[1] - a[1]*b[0];
  }

  /// Cross product of two 3D vectors.
  /// \tparam T floating point type
  /// \param[in] a first vector
  /// \param[in] b second vector
  /// \return \f$ \mathbf{a}\times\mathbf{b} \f$
  template <std::floating_point T>
  [[nodiscard]] constexpr Vec3<T>
  cross( Vec3<T> const & a, Vec3<T> const & b ) noexcept {
    Vec3<T> c;
    cross( a, b, c );
    return c;
  }

  /*\
   |     _             _
   |    /_\  _ _  __ _| |___
   |   / _ \| ' \/ _` | / -_)
   |  /_/ \_\_||_\__, |_\___|
   |             |___/
  \*/

  template <std::floating_point T> class BigAngle;

  /// Angle subtended by a segment of a curve as seen from a segment of another one.
  ///
  /// The angle is stored as a vector \f$ (x,y) \f$ (a point on the plane, so
  /// that no `atan2` is needed), a quadrant sign `s`, an integer number of
  /// turns `sigma` and a bound `e` of the floating point error
  /// (in units of the unit roundoff \f$ u \f$, see `Constants`).  Angles are
  /// accumulated by `BigAngle`.
  /// \tparam T floating point type
  template <std::floating_point T>
  class Angle : public Constants<T> {

    using Constants<T>::u_round;
    using Constants<T>::c_sum;
    using Constants<T>::tau_x;
    using Constants<T>::tau_y;
    using Constants<T>::delta_p;
    using Constants<T>::I_max;

  public:
    /// floating point type used by the class
    using real_type = T;
    /// integer type used for turn numbers and weights
    using int_type  = int;

  private:
    real_type x{0}, y{0};  // vector angle
    real_type e{0};        // floating point error
    int_type  s{0};        // sign quadrant
    int_type  sigma{0};    // 2*pi turn numbers

  public:

    Angle() = default;

    /// Compute the angle of segment `Q1-Q2` seen from segment `P1-P2`
    /// and a rigorous bound of its floating point error: procedure
    /// `buildAngle` of the paper (floating point version).
    ///
    /// The angle is always obtained from the dot and cross products of the two
    /// end point vectors \f$ (x_1,y_1) \f$ and \f$ (x_2,y_2) \f$ (it can be
    /// \f$ O(1) \f$ also when \f$ y_1 \f$ and \f$ y_2 \f$ have the same sign,
    /// i.e. when the end points of the segments nearly touch).  The error bound
    /// encloses \f$ \varepsilon u \f$ from above, where
    /// \f$ \varepsilon = 2.829 + \delta'/\sqrt{R^2-(\delta' u)^2}
    ///  + \delta'/\sqrt{R'^2-(\delta' u)^2} \f$ (Lemma A.9).  The configuration
    /// is certified only if
    /// \f$ (|y_1|>\tau_y \ \text{or}\ x_1>\tau_x) \f$ and
    /// \f$ (|y_2|>\tau_y \ \text{or}\ x_2>\tau_x) \f$ (the computed points keep
    /// away from the branch cut of `atan2`, Lemmas A.7 and A.8) and
    /// \f$ \min\{R,R'\} > \delta' u \f$ with
    /// \f$ R=\mathrm{fl}(\sqrt{x_1^2+y_1^2}) \f$, \f$ R'=\mathrm{fl}(\sqrt{x_2^2+y_2^2}) \f$;
    /// otherwise an error is thrown (the `FAIL` of the paper).
    /// \param[in] P1 first end point of the observing segment
    /// \param[in] P2 second end point of the observing segment
    /// \param[in] Q1 first end point of the observed segment
    /// \param[in] Q2 second end point of the observed segment
    ///
    /// Shared end points are rejected. The writhe algorithm omits incident
    /// pairs before calling this routine.
    /// \throws LK::Error if a coordinate is not finite, if the segments are
    ///         too close (probable intersection) or the angle is ambiguous
    void
    build( std::span<real_type const,3> P1,
           std::span<real_type const,3> P2,
           std::span<real_type const,3> Q1,
           std::span<real_type const,3> Q2 );

    friend class BigAngle<T>;
  };

  /*\
   |   ___ _        _             _
   |  | _ |_)__ _  /_\  _ _  __ _| |___
   |  | _ \ / _` |/ _ \| ' \/ _` | / -_)
   |  |___/_\__, /_/ \_\_||_\__, |_\___|
   |        |___/           |___/
  \*/

  /// Sum of angles with error propagation.
  ///
  /// The accumulated angle is kept as a rescaled direction \f$ (X,Y) \f$
  /// plus the integer number of full turns `SIGMA`.  The rigorous bound of the
  /// accumulated error (in units of the unit roundoff \f$ u \f$) is split in an
  /// integer part `I` and a fractional part `R`, so that very long sums do not lose
  /// the error information.  After summing all the contributions of two closed
  /// curves, `getSigma()` is the linking number, certified if
  /// \f$ \mathrm{getError()}/2\pi < 1/2 \f$ (the accumulation fails earlier, when
  /// the bound reaches \f$ \pi/2 \f$, see `Constants::I_max`).
  /// \tparam T floating point type
  template <std::floating_point T>
  class BigAngle : public Constants<T> {

    using Constants<T>::u_round;
    using Constants<T>::c_sum;
    using Constants<T>::I_max;

  public:
    /// floating point type used by the class
    using real_type = T;
    /// Accumulation is wider than the public linking number type.
    using int_type  = std::int64_t;

  private:
    // angle part
    real_type X{1}, Y{0};
    int_type  SIGMA{0};
    int       S{-1};
    // error propagation
    std::uint64_t I{0};
    real_type     R{0};

    T principal_angle() const;
    BigAngle & combine( T x, T y, int s, int_type turns,
                        std::uint64_t integer_error, T error, bool subtract );

  public:

    BigAngle() = default;

    /// Add the angle `a` and update the error bound.
    /// \param[in] a angle to add
    /// \return `*this`
    /// \throws LK::Error if the error budget or the signed turn range is exceeded
    BigAngle<T> & operator += ( Angle<T>    const & a );

    /// Subtract the angle `a` and update the error bound.
    /// \param[in] a angle to subtract
    /// \return `*this`
    /// \throws LK::Error if the error budget or the signed turn range is exceeded
    BigAngle<T> & operator -= ( Angle<T>    const & a );

    /// Add the partial sum `a` (e.g. computed by another thread).
    /// \param[in] a partial sum to add
    /// \return `*this`
    /// \throws LK::Error if the error budget or the signed turn range is exceeded
    BigAngle<T> & operator += ( BigAngle<T> const & a );

    /// Subtract the partial sum `a`.
    /// \param[in] a partial sum to subtract
    /// \return `*this`
    /// \throws LK::Error if the error budget or the signed turn range is exceeded
    BigAngle<T> & operator -= ( BigAngle<T> const & a );

    /// Reset to the angle 0 with null error.
    void
    init() noexcept {
      X     = 1;
      Y     = 0;
      S     = -1;
      SIGMA = 0;
      I     = 0;
      R     = 0;
    }

    /// \return number of full \f$ 2\pi \f$ turns of the accumulated angle;
    ///         for two closed curves this is their linking number
    [[nodiscard]] int_type  getSigma() const noexcept { return SIGMA; }

    /// \return rigorous bound of the absolute floating point error of the
    ///         accumulated triple in radians, rounded outwards. This excludes
    ///         conversion to a scalar angle by `getAngle` or `getFraction`.
    [[nodiscard]] real_type getError() const noexcept {
      if ( I == 0 ) return R*u_round;
      return detail::up( detail::up(real_type(I)) + R ) * u_round;
    }

    /// \return the accumulated angle \f$ \mathrm{atan2}(Y,X)+2\pi\,\mathrm{SIGMA} \f$
    [[nodiscard]] real_type getAngle() const;

    /// \return the accumulated angle divided by \f$ 2\pi \f$, i.e.
    ///         \f$ \mathrm{atan2}(Y,X)/(2\pi)+\mathrm{SIGMA} \f$
    [[nodiscard]] real_type getFraction() const;

    /// Check that the fractional part of the accumulated angle is compatible
    /// with zero within the error bound, \f$ |\mathrm{atan2}(Y,X)| \le
    /// (\pi/2)\,\mathrm{getError()} \f$.
    /// \throws LK::Error if the check fails
    void checkSigma() const;

    /// Print the internal state (`X`, `Y`, `SIGMA`, `S`, `I`, `R`) for debugging.
    /// \param[in,out] stream output stream
    /// \param[in]     a      object to print
    /// \return `stream`
    friend
    std::ostream &
    operator << ( std::ostream & stream, BigAngle<T> const & a ) {
      stream
        << "X = " << a.X << " Y = " << a.Y
        << " SIGMA = " << a.SIGMA
        << " S = " << a.S
        << " I = " << a.I
        << " R = " << a.R;
      return stream;
    }

  };

  /*\
   |   _    _      _   _           _  _            _
   |  | |  (_)_ _ | |_(_)_ _  __ _| \| |_  _ _ __ | |__  ___ _ _
   |  | |__| | ' \| / / | ' \/ _` | .` | || | '  \| '_ \/ -_) '_|
   |  |____|_|_||_|_\_\_|_||_\__, |_|\_|\_,_|_|_|_|_.__/\___|_|
   |                         |___/
  \*/

  /// Store closed polygonal curves and compute linking numbers and writhe.
  ///
  /// The linking number of two disjoint closed curves \f$ \gamma_1,\gamma_2 \f$ is
  /// \f[
  ///   \mathrm{lk}(\gamma_1,\gamma_2) = \frac{1}{4\pi}
  ///   \oint_{\gamma_1}\oint_{\gamma_2}
  ///   \frac{(\mathbf{x}-\mathbf{y})\cdot(d\mathbf{x}\times d\mathbf{y})}
  ///        {\|\mathbf{x}-\mathbf{y}\|^3},
  /// \f]
  /// and for polygonal curves it is the sum over all segment pairs of the
  /// subtended (solid) angles divided by \f$ 4\pi \f$.  Every contribution
  /// carries a rigorous bound of its floating point error; the result is
  /// *certified* if the total error divided by \f$ 2\pi \f$ (the `fraction`
  /// returned by `evaluate()`) is smaller than \f$ 1/2 \f$, because the exact
  /// value is an integer.  The writhe is the same double integral on a single
  /// curve, evaluated once per unordered pair of nonincident edges.
  /// The caller supplies closed chains with disjoint supports for linking.
  /// Turn counts are checked in 64 bits. An answer outside the public
  /// \c int range raises \c LK::Error before conversion.
  ///
  /// A curve is a sequence of segments, each with an integer weight
  /// (weight 0 segments are ignored, a weight \f$ w>1 \f$ counts the segment
  /// \f$ w \f$ times, negative weights reverse orientation).
  /// Weights are applied by binary doubling and addition.
  ///
  /// \par Thread safety
  /// Methods `eval*`, `evaluate`, `writhe*` are thread safe with respect to
  /// each other (not with respect to methods modifying the curves).
  /// The class is not copyable.
  /// \tparam T floating point type
  template <std::floating_point T>
  class LinkingNumber : public Constants<T> {

    using Constants<T>::u_round;
    using Constants<T>::I_max;

  public:
    /// floating point type used by the class
    using real_type = T;
    /// integer type used for linking numbers and weights
    using int_type  = int;

    /// Simple point type, any type with `x`, `y`, `z` members can be used.
    struct pnt3 {
      real_type x; ///< x coordinate
      real_type y; ///< y coordinate
      real_type z; ///< z coordinate
    };

  private:

    struct Segment {
      Vec3<T>  P1{};
      Vec3<T>  P2{};
      int_type weight{0};
    };

    using CURVE = std::vector<Segment>;

    unsigned                      numThread{1};
    mutable std::atomic<unsigned> _lk_computed{0};
    std::vector<CURVE>            curves;

    void check_curve( unsigned ncurve, std::string_view who ) const;
    void check_pair( unsigned i_curve, unsigned j_curve, std::string_view who ) const;

    void
    eval_row( Vec3<T> const & P1,
              Vec3<T> const & P2,
              CURVE   const & curve,
              BigAngle<T>   & out_angle ) const;

    void
    eval_rows( std::size_t    istart,
               std::size_t    nstep,
               CURVE const &  curveA,
               CURVE const &  curveB,
               BigAngle<T>  & out_angle ) const;

    void
    writhe_row( std::size_t     i_skip,
                Vec3<T> const & P1,
                Vec3<T> const & P2,
                CURVE   const & curve,
                BigAngle<T>   & out_angle ) const;
    void
    writhe_rows( std::size_t    istart,
                 std::size_t    nstep,
                 CURVE const &  curve,
                 BigAngle<T>  & out_angle ) const;

  public:

    // copy is disabled (the object owns the curves and an atomic counter)
    LinkingNumber( LinkingNumber const & )            = delete;
    LinkingNumber & operator = ( LinkingNumber const & ) = delete;

    /// Build an object storing `tot_curve` (initially empty) curves.
    /// The number of threads is set to `std::thread::hardware_concurrency()`.
    /// \param[in] tot_curve number of curves
    explicit LinkingNumber( unsigned tot_curve );
    ~LinkingNumber() = default;

    /// Initialize the class for `tot_curve` curves (all stored curves are
    /// discarded and the number of threads is reset to the default).
    /// \param[in] tot_curve number of curves
    void
    setup( unsigned tot_curve );

    /// \return number of worker threads used by `eval_mt`, `writhe_mt`, `evals`
    [[nodiscard]] unsigned num_threads() const noexcept { return numThread; }

    /// Set the number of worker threads.
    /// \param[in] n number of threads, 0 means `std::thread::hardware_concurrency()`
    void set_num_threads( unsigned n ) noexcept;

    /// Empty curve `ncurve` and reserve memory for `reserve_pnts` points.
    /// \param[in] ncurve       curve index in `[0,tot_curve)`
    /// \param[in] reserve_pnts number of points to reserve (0: no reservation)
    /// \throws LK::Error if `ncurve` is out of range
    void
    reset( unsigned ncurve, unsigned reserve_pnts = 0 );

    /// Start curve `ncurve` (previous content discarded) with first point `[x,y,z]`.
    /// \param[in] ncurve curve index in `[0,tot_curve)`
    /// \param[in] x     x coordinate of the point
    /// \param[in] y     y coordinate of the point
    /// \param[in] z     z coordinate of the point
    /// \throws LK::Error if `ncurve` is out of range
    void
    init_curve( unsigned  ncurve,
                real_type x,
                real_type y,
                real_type z );

    /// Add point `[x,y,z]` to curve `ncurve`; the segment from the previous
    /// point to the new one gets weight `weight`.
    /// \param[in] ncurve curve index in `[0,tot_curve)`
    /// \param[in] x     x coordinate of the point
    /// \param[in] y     y coordinate of the point
    /// \param[in] z     z coordinate of the point
    /// \param[in] weight weight of the segment ending at the new point
    /// \throws LK::Error if `ncurve` is out of range
    void
    add_point( unsigned  ncurve,
               real_type x,
               real_type y,
               real_type z,
               int_type  weight = 1 );

    /// Close curve `ncurve`: the last segment ends at the first point of the
    /// curve and gets weight `weight`.
    /// \param[in] ncurve curve index in `[0,tot_curve)`
    /// \param[in] weight weight of the closing segment
    /// \throws LK::Error if `ncurve` is out of range or the curve is empty
    void
    close_curve( unsigned ncurve, int_type weight = 1 );

    /// Append the segment `[x1,y1,z1]-[x2,y2,z2]` with weight `weight` to curve `ncurve`.
    /// \param[in] ncurve curve index in `[0,tot_curve)`
    /// \param[in] x1     x coordinate of the first end point
    /// \param[in] y1     y coordinate of the first end point
    /// \param[in] z1     z coordinate of the first end point
    /// \param[in] x2     x coordinate of the second end point
    /// \param[in] y2     y coordinate of the second end point
    /// \param[in] z2     z coordinate of the second end point
    /// \param[in] weight weight of the segment (0 means ignored)
    /// \throws LK::Error if `ncurve` is out of range
    void
    add_segment( unsigned  ncurve,
                 real_type x1,
                 real_type y1,
                 real_type z1,
                 real_type x2,
                 real_type y2,
                 real_type z2,
                 int_type  weight );

    /// Set curve `i_curve` from a range of points with members `x`, `y`, `z`;
    /// the polygon is closed (all weights 1).
    /// \tparam R range type satisfying `PointRange<R,T>`
    /// \param[in] i_curve curve index in `[0,tot_curve)`
    /// \param[in] pnts    the vertices of the polygon
    /// \throws LK::Error if `i_curve` is out of range
    template <typename R>
    requires PointRange<R,T>
    void
    add_curve( unsigned i_curve, R && pnts ) {
      if constexpr ( std::ranges::sized_range<R> )
        reset( i_curve, static_cast<unsigned>(std::ranges::size(pnts)) );
      else
        reset( i_curve );
      bool first = true;
      for ( auto const & p : pnts ) {
        if ( first ) { init_curve( i_curve, p.x, p.y, p.z );    first = false; }
        else         { add_point( i_curve, p.x, p.y, p.z, 1 ); }
      }
      if ( !first ) close_curve( i_curve );
    }

    /// Set curve `i_curve` from a contiguous sequence of `std::array<T,3>`;
    /// the polygon is closed (all weights 1).
    /// \param[in] i_curve curve index in `[0,tot_curve)`
    /// \param[in] pnts    the vertices of the polygon
    /// \throws LK::Error if `i_curve` is out of range
    void
    add_curve( unsigned i_curve, std::span<Vec3<T> const> pnts );

    /// Set curve `i_curve` from `a_size` points stored as `a[i][0..2]`;
    /// the polygon is closed (all weights 1).
    /// \param[in] i_curve curve index in `[0,tot_curve)`
    /// \param[in] a       array of `a_size` points
    /// \param[in] a_size  number of points
    /// \throws LK::Error if `i_curve` is out of range
    void
    add_curve( unsigned i_curve, real_type const a[][3], unsigned a_size );

    /// Compute the linking number `lk` of curves `i_curve` and `j_curve`
    /// (single thread). The input must consist of disjoint closed chains.
    /// The residual check can detect some violations of this precondition.
    /// A successful call respects the angular budget and the `int` range.
    /// Empty curves give `lk=0, fraction=0`.
    /// A curve cannot be linked with itself (its self linking is the writhe,
    /// see `writhe`): `i_curve == j_curve` is an error.
    /// \param[in]  i_curve  index of the first curve
    /// \param[in]  j_curve  index of the second curve
    /// \param[out] lk       the linking number
    /// \param[out] fraction error bound divided by \f$ 2\pi \f$
    /// \throws LK::Error if an index is out of range, if `i_curve == j_curve`,
    ///         if two segments are too close (see `Angle::build`) or if the
    ///         residual angle check fails (e.g. an open polyline)
    void
    evaluate( unsigned   i_curve,
              unsigned   j_curve,
              int_type & lk,
              T        & fraction ) const;

    /// Certified linking number of curves `i_curve` and `j_curve` (single thread).
    /// \param[in] i_curve index of the first curve
    /// \param[in] j_curve index of the second curve
    /// \return the linking number
    /// \throws LK::Error if the result is not certified (`fraction >= 0.5`,
    ///         see `evaluate()`, or the residual angle check fails), an index
    ///         is out of range, `i_curve == j_curve` (a curve cannot be linked
    ///         with itself, use `writhe`) or the curves are too close
    [[nodiscard]] int_type
    eval( unsigned i_curve, unsigned j_curve ) const;

    /// Load two curves in slot 0 and 1 and compute their certified linking number.
    /// The object is resized to (at least) 2 curves if necessary.
    /// \tparam A range type satisfying `PointRange<A,T>`
    /// \tparam B range type satisfying `PointRange<B,T>`
    /// \param[in] a vertices of the first closed polygon
    /// \param[in] b vertices of the second closed polygon
    /// \return the linking number
    /// \throws LK::Error if the result is not certified or the curves are too close
    template <typename A, typename B>
    requires ( PointRange<A,T> && PointRange<B,T> )
    int_type
    eval( A && a, B && b ) {
      if ( curves.size() < 2 ) setup( 2 );
      add_curve( 0, std::forward<A>(a) );
      add_curve( 1, std::forward<B>(b) );
      return eval( 0, 1 );
    }

    /// Load two curves in slot 0 and 1 from contiguous `std::array<T,3>` sequences
    /// and compute their certified linking number.
    /// \param[in] a vertices of the first closed polygon
    /// \param[in] b vertices of the second closed polygon
    /// \return the linking number
    /// \throws LK::Error if the result is not certified or the curves are too close
    int_type
    eval( std::span<Vec3<T> const> a, std::span<Vec3<T> const> b ) {
      if ( curves.size() < 2 ) setup( 2 );
      add_curve( 0, a );
      add_curve( 1, b );
      return eval( 0, 1 );
    }

    /// Load two curves in slot 0 and 1 from arrays of points `a[i][0..2]`
    /// and compute their certified linking number.
    /// \param[in] a      points of the first closed polygon
    /// \param[in] size_a number of points of `a`
    /// \param[in] b      points of the second closed polygon
    /// \param[in] size_b number of points of `b`
    /// \return the linking number
    /// \throws LK::Error if the result is not certified or the curves are too close
    int_type
    eval( real_type const a[][3], unsigned size_a,
          real_type const b[][3], unsigned size_b ) {
      if ( curves.size() < 2 ) setup( 2 );
      add_curve( 0, a, size_a );
      add_curve( 1, b, size_b );
      return eval( 0, 1 );
    }

    /// Multi-threaded version of `eval`: the segments of the first curve are
    /// distributed over `num_threads()` threads and the partial sums are
    /// merged; the result is checked with `BigAngle::checkSigma`.
    /// Empty curves give 0.
    /// \param[in] i_curve index of the first curve
    /// \param[in] j_curve index of the second curve
    /// \return the linking number
    /// \throws LK::Error if the result is not certified, an index is out of
    ///         range, `i_curve == j_curve` (a curve cannot be linked with
    ///         itself, use `writhe`) or the curves are too close (first error
    ///         of the workers)
    [[nodiscard]] int_type
    eval_mt( unsigned i_curve, unsigned j_curve ) const;

    /// Matrix of certified linking numbers (column major): for
    /// `i_curve[0..ni-1]` and `j_curve[0..nj-1]` it is
    /// `mat[i+j*ni] = eval(i_curve[i],j_curve[j])`.
    /// The `ni*nj` entries are distributed over `num_threads()` threads.
    /// Nothing is done if `i_curve` or `j_curve` is empty.
    /// An entry asking for a curve against itself (`i_curve[i] == j_curve[j]`)
    /// is an error, detected before any computation (the output is untouched).
    /// \param[in]  i_curve indices of the curves of the rows
    /// \param[in]  j_curve indices of the curves of the columns
    /// \param[out] mat     output, at least `ni*nj` entries, column major
    /// \throws LK::Error if `mat` is too small, an index is out of range, an
    ///         entry has `i_curve[i] == j_curve[j]` or a linking number is not
    ///         certified (first error of the workers)
    void
    evals( std::span<unsigned const> i_curve,
           std::span<unsigned const> j_curve,
           std::span<int_type>       mat ) const;

    /// Pointer version of the span `evals`: column major matrix of certified
    /// linking numbers, `mat[i+j*ni] = eval(i_curve[i],j_curve[j])`.
    /// \param[in]  i_curve indices of the curves of the rows
    /// \param[in]  ni      number of rows
    /// \param[in]  j_curve indices of the curves of the columns
    /// \param[in]  nj      number of columns
    /// \param[out] mat     output, `ni*nj` entries, column major
    /// \throws LK::Error see the span version
    void
    evals( unsigned const i_curve[], unsigned ni,
           unsigned const j_curve[], unsigned nj,
           int_type mat[] ) const {
      evals( std::span<unsigned const>(i_curve,ni),
             std::span<unsigned const>(j_curve,nj),
             std::span<int_type>(mat, std::size_t(ni)*nj) );
    }

    /// Same as above, but store the result in any matrix-like object with `mat(i,j)`.
    /// \tparam MAT matrix type such that `mat(i,j) = int_type(0)` is valid
    /// \param[in]  i_curve indices of the curves of the rows
    /// \param[in]  ni      number of rows
    /// \param[in]  j_curve indices of the curves of the columns
    /// \param[in]  nj      number of columns
    /// \param[out] mat     output, `mat(i,j) = eval(i_curve[i],j_curve[j])`
    /// \throws LK::Error see the span version
    template <typename MAT>
    requires requires( MAT & m, unsigned i, unsigned j ) { m(i,j) = int_type(0); }
    void
    evals( unsigned const i_curve[], unsigned ni,
           unsigned const j_curve[], unsigned nj,
           MAT & mat ) const {
      if ( ni == 0 || nj == 0 ) return;
      std::vector<int_type> row_mat( std::size_t(ni)*nj );
      evals( i_curve, ni, j_curve, nj, row_mat.data() );
      for ( unsigned i = 0; i < ni; ++i )
        for ( unsigned j = 0; j < nj; ++j )
          mat(i,j) = row_mat[i+std::size_t(j)*ni];
    }

    /// \return number of linking numbers computed so far
    [[nodiscard]] unsigned lk_computed() const noexcept { return _lk_computed; }

    /// Writhe of curve `i_curve` (single thread): the Gauss double integral
    /// of the curve with itself divided by \f$ 4\pi \f$, computed as the sum
    /// over unordered pairs of segments, accounting for both orders.
    /// Incident segments are identified by an exact common vertex. Disjoint
    /// closed components can be stored in any order, without separators.
    /// The absolute bound includes reconstruction, assuming atan2 has
    /// absolute error at most 8u radians and pi relative error at most u.
    /// Empty curves give 0.
    /// \param[in]  i_curve index of the curve
    /// \param[out] err     bound of the absolute error of the result
    /// \return the writhe
    /// \throws LK::Error if the index is out of range or two segments are too close
    [[nodiscard]] real_type
    writhe( unsigned i_curve, real_type & err ) const;

    /// Multi-threaded version of `writhe` using `num_threads()` threads.
    /// \param[in]  i_curve index of the curve
    /// \param[out] err     bound of the absolute error of the result
    /// \return the writhe
    /// \throws LK::Error if the index is out of range or two segments are too
    ///         close (first error of the workers)
    [[nodiscard]] real_type
    writhe_mt( unsigned i_curve, real_type & err ) const;

  };

  extern template class Angle<float>;
  extern template class Angle<double>;
  extern template class Angle<long double>;

  extern template class BigAngle<float>;
  extern template class BigAngle<double>;
  extern template class BigAngle<long double>;

  extern template class LinkingNumber<float>;
  extern template class LinkingNumber<double>;
  extern template class LinkingNumber<long double>;

}

#endif
