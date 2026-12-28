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

  /// Constants used in the error certification.
  ///
  /// \par Units of the tolerances
  /// All tolerances are expressed in units of
  /// \f$ \epsilon = \f$ `std::numeric_limits<T>::epsilon()` \f$ = 2u \f$,
  /// where \f$ u \f$ is the unit roundoff.  The error analysis of the paper
  /// (Appendix A) is carried out in units of \f$ u \f$: a-posteriori bound
  /// \f$ 54.80\,u \f$, thresholds \f$ 50.03\,u \f$ and \f$ 22.35\,u \f$,
  /// error of the triple sum \f$ 2.829\,u \f$.  Using \f$ \epsilon \f$ in place
  /// of \f$ u \f$ gives a safety margin of about a factor 2 with respect to
  /// that analysis.  The constants below are not modified by this convention.
  /// \tparam T floating point type
  template <std::floating_point T>
  struct Constants {
    /// machine epsilon `std::numeric_limits<T>::epsilon()`
    static constexpr T u_epsi   = std::numeric_limits<T>::epsilon();
    /// threshold on the x-coordinate, \f$ 57.515\,\epsilon \f$
    static constexpr T u_epsi_x = T(57.515) * std::numeric_limits<T>::epsilon();
    /// threshold on the y-coordinate, \f$ 20.257\,\epsilon \f$
    static constexpr T u_epsi_y = T(20.257) * std::numeric_limits<T>::epsilon();
    /// maximum value of the integer part of the error,
    /// \f$ 1.570796327/\epsilon \f$ (saturated to the `std::uint64_t` range)
    static constexpr std::uint64_t I_max =
      detail::to_u64_saturated( T(1.570796327) / std::numeric_limits<T>::epsilon() );
  };

  /*\
   |               _     _____ ____
   |   _ __  _ __ | |_  |___ /|  _ \
   |  | '_ \| '_ \| __|   |_ \| | | |
   |  | |_) | | | | |_   ___) | |_| |
   |  | .__/|_| |_|\__| |____/|____/
   |  |_|
  \*/

  /// Euclidean norm of a 3D vector, computed with `std::hypot`
  /// (no spurious overflow or underflow).
  /// \tparam T floating point type
  /// \param[in] v the vector
  /// \return \f$ \|\mathbf{v}\|_2 \f$
  template <std::floating_point T>
  [[nodiscard]] inline T
  norm3( Vec3<T> const & v ) noexcept
  { return std::hypot( std::hypot(v[0],v[1]), v[2] ); }

  /// Scalar product of two 3D vectors.
  /// \tparam T floating point type
  /// \param[in] a first vector
  /// \param[in] b second vector
  /// \return \f$ \mathbf{a}\cdot\mathbf{b} \f$
  template <std::floating_point T>
  [[nodiscard]] constexpr T
  dot3( Vec3<T> const & a, Vec3<T> const & b ) noexcept
  { return a[0]*b[0] + a[1]*b[1] + a[2]*b[2]; }

  /// Euclidean distance of two points, computed with `std::hypot`.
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
  /// (in units of the machine epsilon).  Angles are accumulated by
  /// `BigAngle`.
  /// \tparam T floating point type
  template <std::floating_point T>
  class Angle : public Constants<T> {

    using Constants<T>::u_epsi;
    using Constants<T>::u_epsi_x;
    using Constants<T>::u_epsi_y;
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
    /// and a rigorous bound of its floating point error.
    ///
    /// The angle is always obtained from the dot and cross products of the two
    /// end point vectors \f$ (x_1,y_1) \f$ and \f$ (x_2,y_2) \f$; it is not
    /// assumed null when \f$ y_1 \f$ and \f$ y_2 \f$ have the same sign (it
    /// can be \f$ O(1) \f$ when the end points of the segments nearly touch).
    /// In that case the configuration is certified only if both \f$ x_1 \f$
    /// and \f$ x_2 \f$ exceed `u_epsi_x`, otherwise an error is thrown.
    /// \param[in] P1 first end point of the observing segment
    /// \param[in] P2 second end point of the observing segment
    /// \param[in] Q1 first end point of the observed segment
    /// \param[in] Q2 second end point of the observed segment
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
  /// The accumulated angle is kept as a unit vector direction \f$ (X,Y) \f$
  /// plus the integer number of full turns `SIGMA`.  The rigorous bound of the
  /// accumulated error (in units of the machine epsilon) is split in an integer
  /// part `I` and a fractional part `R`, so that very long sums do not lose
  /// the error information.  After summing all the contributions of two closed
  /// curves, `getSigma()` is the linking number, certified if
  /// \f$ \mathrm{getError()}/2\pi < 1/2 \f$.
  /// \tparam T floating point type
  template <std::floating_point T>
  class BigAngle : public Constants<T> {

    using Constants<T>::u_epsi;
    using Constants<T>::u_epsi_x;
    using Constants<T>::u_epsi_y;
    using Constants<T>::I_max;

  public:
    /// floating point type used by the class
    using real_type = T;
    /// integer type used for turn numbers
    using int_type  = int;

  private:
    // angle part
    real_type X{0}, Y{0};
    int_type  SIGMA{0}, S{0};
    // error propagation
    std::uint64_t I{0};
    real_type     R{0};

  public:

    BigAngle() = default;

    /// Add the angle `a` and update the error bound.
    /// \param[in] a angle to add
    /// \return `*this`
    /// \throws LK::Error if the accumulated error exceeds `Constants::I_max`
    BigAngle<T> & operator += ( Angle<T>    const & a );

    /// Subtract the angle `a` and update the error bound.
    /// \param[in] a angle to subtract
    /// \return `*this`
    /// \throws LK::Error if the accumulated error exceeds `Constants::I_max`
    BigAngle<T> & operator -= ( Angle<T>    const & a );

    /// Add the partial sum `a` (e.g. computed by another thread).
    /// \param[in] a partial sum to add
    /// \return `*this`
    /// \throws LK::Error if the accumulated error exceeds `Constants::I_max`
    BigAngle<T> & operator += ( BigAngle<T> const & a );

    /// Subtract the partial sum `a`.
    /// \param[in] a partial sum to subtract
    /// \return `*this`
    /// \throws LK::Error if the accumulated error exceeds `Constants::I_max`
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
    ///         accumulated angle, \f$ (I+R)\,\epsilon \f$
    [[nodiscard]] real_type getError() const noexcept { return real_type(I)*u_epsi+R*u_epsi; }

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
  /// curve (each segment against all the others but itself and its two
  /// neighbours).
  ///
  /// A curve is a sequence of segments, each with an integer weight
  /// (weight 0 segments are ignored, a weight \f$ w>1 \f$ counts the segment
  /// \f$ w \f$ times, negative weights reverse orientation).
  ///
  /// \par Thread safety
  /// Methods `eval*`, `evaluate`, `writhe*` are thread safe with respect to
  /// each other (not with respect to methods modifying the curves).
  /// The class is not copyable.
  /// \tparam T floating point type
  template <std::floating_point T>
  class LinkingNumber : public Constants<T> {

    using Constants<T>::u_epsi;
    using Constants<T>::u_epsi_x;
    using Constants<T>::u_epsi_y;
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
    /// (single thread).  The residual angle is checked as in `eval_mt`
    /// (`BigAngle::checkSigma`), so that e.g. an open polyline is refused.
    /// The bound `fraction < 0.5` is not enforced here (`eval` does it):
    /// the result is certified if and only if `fraction < 0.5`.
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
    /// of the angles subtended by each pair of non adjacent segments.
    /// The value is not an integer in general, `err` bounds its absolute error.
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
