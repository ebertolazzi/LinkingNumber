/*--------------------------------------------------------------------------*\
 |                                                                          |
 |  LK : Linking Number                                                     |
 |                                                                          |
 |  file          : linking_number.cc                                       |
 |  authors       : Enrico Bertolazzi                                       |
 |  affiliations  :                                                         |
 |                                                                          |
 |      Department of Industrial Engineering                                |
 |      University of Trento                                                |
 |      Via Sommarive 9, I-38123, Povo, Trento                              |
 |      email : enrico.bertolazzi@unitn.it                                  |
 |                                                                          |
\*--------------------------------------------------------------------------*/

#include "linking_number.hh"

#include <algorithm>
#include <cmath>
#include <exception>
#include <numbers>
#include <sstream>
#include <thread>

#ifndef LK_ASSERT
  //! throw `LK::Error` with message `MSG` (stream syntax) if `COND` is false
  #define LK_ASSERT(COND,MSG)                      \
    do {                                           \
      if ( !(COND) ) [[unlikely]] {                \
        std::ostringstream lk_assert_ost_;         \
        lk_assert_ost_ << MSG;                     \
        throw ::LK::Error( lk_assert_ost_.str() ); \
      }                                            \
    } while ( false )
#endif

namespace LK {

  using std::abs;
  using detail::down;
  using detail::up;

  namespace {

    // ------------------------------------------------------------------------
    //  run `fun(t)`, t = 0..n-1, on `n` threads; first exception is rethrown
    // ------------------------------------------------------------------------
    template <typename F>
    void
    run_workers( unsigned n, F && fun ) {
      if ( n <= 1 ) { fun(0u); return; }
      std::vector<std::exception_ptr> errors( n );
      {
        std::vector<std::jthread> workers;
        workers.reserve( n );
        for ( unsigned t = 0; t < n; ++t )
          workers.emplace_back( [&fun,&errors,t]() {
            try { fun(t); } catch (...) { errors[t] = std::current_exception(); }
          } );
      } // jthread destructors join
      for ( auto const & e : errors )
        if ( e ) std::rethrow_exception( e );
    }

    // ------------------------------------------------------------------------
    //  Error accumulation of procedure `link` of the paper (units of u):
    //    I <- I + floor(E),  R <- E - floor(E),  fail unless I < I_max.
    //  `I_add` is the integer part of an error already accumulated elsewhere
    //  (merge of partial sums).  The conversion to `std::uint64_t` and the sum
    //  are done only when they cannot overflow (E can be huge when R is just
    //  above the threshold delta' u).  Returns false (nothing modified) if the
    //  bound I_max is reached or E is NaN.
    // ------------------------------------------------------------------------
    template <std::floating_point T>
    [[nodiscard]] bool
    add_error( std::uint64_t & I, T & R, std::uint64_t I_add, T E ) noexcept {
      constexpr std::uint64_t I_max = Constants<T>::I_max;
      if ( !( E < static_cast<T>(I_max) ) ) return false;   // also NaN
      T const fE = std::floor( E );
      auto const f = static_cast<std::uint64_t>( fE );       // < 2^64
      if ( I_add >= I_max ) return false;
      std::uint64_t room = I_max - I_add;                    // > 0
      if ( I >= room ) return false;
      room -= I;                                             // > 0
      if ( f >= room ) return false;
      I += I_add + f;
      R  = E - fE;
      return true;
    }

    // Check before doing signed arithmetic, including subtraction of INT64_MIN.
    std::int64_t
    checked_turns( std::int64_t a, std::int64_t b, bool subtract ) {
      constexpr auto lo = std::numeric_limits<std::int64_t>::min();
      constexpr auto hi = std::numeric_limits<std::int64_t>::max();
      if ( subtract ) {
        LK_ASSERT( b > 0 ? a >= lo+b : a <= hi+b, "turn count out of range" );
        return a-b;
      }
      LK_ASSERT( b > 0 ? a <= hi-b : a >= lo-b, "turn count out of range" );
      return a+b;
    }

    template <std::floating_point T>
    int
    checked_link( BigAngle<T> const & total ) {
      total.checkSigma();
      auto const turns = total.getSigma();
      LK_ASSERT( turns >= std::numeric_limits<int>::min() && turns <= std::numeric_limits<int>::max(),
                 "linking number out of int range: " << turns );
      return static_cast<int>(turns);
    }

    template <std::floating_point T>
    T
    upper_ratio( T radius ) {
      // The input radius is the computed R of Lemma A.9. At fixed R
      // the ratio increases with delta. Enclose its denominator from below.
      // For well separated directions (du/radius)^2 <= u. Then
      // 1/sqrt(1-u) <= 1+u, so a precomputed upper numerator suffices.
      constexpr T u = Constants<T>::u_round;
      constexpr T delta = Constants<T>::delta_p;
      constexpr T du = delta*u;
      constexpr int k = std::min(63, std::numeric_limits<T>::digits/2);
      constexpr T limit = delta / T(std::uint64_t(1) << k);
      constexpr T numerator = delta*(1+2*u) + 64*u; // successor in [32,64)
      if ( radius >= limit ) return up( numerator/radius );

      T const square = down( down(radius-du) * down(radius+du) );
      LK_ASSERT( square > 0, "Angle::build, unresolved error denominator" );
      T const lower = down( std::sqrt(square) );
      LK_ASSERT( lower > 0, "Angle::build, unresolved error denominator" );
      return up( delta/lower );
    }

    template <std::floating_point T, typename Term>
    void
    add_weighted( BigAngle<T> & sum, Term const & term, int weight ) {
      if ( weight ==  1 ) { sum += term; return; }
      if ( weight == -1 ) { sum -= term; return; }
      if ( weight ==  0 ) return;

      // Unsigned subtraction also gives the magnitude of INT_MIN.
      unsigned n = static_cast<unsigned>(weight);
      if ( weight < 0 ) n = 0u - n;
      BigAngle<T> power;
      if constexpr ( std::same_as<Term,BigAngle<T>> ) power = term;
      else power += term;
      for (;;) {
        if ( n & 1u ) {
          if ( weight < 0 ) sum -= power;
          else              sum += power;
        }
        n >>= 1;
        if ( n == 0 ) return;
        power += power; // combine reads both errors before committing the sum
      }
    }

    template <std::floating_point T>
    T
    finish_writhe( BigAngle<T> const & total, T & err ) {
      // One copy of each unordered pair was accumulated. The final
      // doubling is exact. Include atan2 and scalar reconstruction.
      T const bound   = total.getError();
      T const angular = bound == 0 ? 0 : up( bound / down(std::numbers::pi_v<T>) );
      T const turns   = total.getSigma() == 0 ? 0 : up( abs(T(total.getSigma())) );
      T const scalar  = (16*Constants<T>::u_round) * up( 1+turns );
      err = up( angular+scalar );
      return 2*total.getFraction();
    }

    unsigned
    default_threads() noexcept {
      return std::max( 1u, std::thread::hardware_concurrency() );
    }

  }

  // ------------------------------------------------------------------------

  /*\
   |     _             _
   |    /_\  _ _  __ _| |___
   |   / _ \| ' \/ _` | / -_)
   |  /_/ \_\_||_\__, |_\___|
   |             |___/
  \*/

  template <std::floating_point T>
  void
  Angle<T>::build(
    std::span<real_type const,3> P1,
    std::span<real_type const,3> P2,
    std::span<real_type const,3> Q1,
    std::span<real_type const,3> Q2
  ) {

    Vec3<T> alpha = { Q1[0]-P1[0], Q1[1]-P1[1], Q1[2]-P1[2] };
    Vec3<T> beta  = { Q1[0]-P2[0], Q1[1]-P2[1], Q1[2]-P2[2] };
    Vec3<T> gamma = { Q2[0]-P2[0], Q2[1]-P2[1], Q2[2]-P2[2] };
    Vec3<T> omega = { Q2[0]-P1[0], Q2[1]-P1[1], Q2[2]-P1[2] };

    // Incident pairs in the writhe are omitted by the caller. For the
    // linking number a common vertex violates the disjointness hypothesis.
    constexpr Vec3<T> zero{};
    LK_ASSERT( alpha != zero && beta != zero && gamma != zero && omega != zero,
               "Angle::build, segments share an endpoint" );
    detail::normalize3(alpha);
    detail::normalize3(beta);
    detail::normalize3(gamma);
    detail::normalize3(omega);

    Vec3<T> t1 = { alpha[0] + gamma[0], alpha[1] + gamma[1], alpha[2] + gamma[2] };
    Vec3<T> t2 = cross( alpha, gamma );

    real_type tmp = 1+dot3(alpha,gamma);

    real_type x1 = tmp + dot3(beta,t1);
    real_type y1 = dot3(beta,t2);
    real_type x2 = tmp + dot3(omega,t1);
    real_type y2 = dot3(omega,t2); // WHEN omega ~ 0 y2 may have wrong sign!

    LK_ASSERT(
      std::isfinite(x1) && std::isfinite(y1) &&
      std::isfinite(x2) && std::isfinite(y2),
      "found non-finite value(s):" <<
      "\nx1 = " << x1 <<
      "\ny1 = " << y1 <<
      "\nx2 = " << x2 <<
      "\ny2 = " << y2
    );

    // Branch cut guard (Lemmas A.7, A.8 and A.9): the computed points (x1,-y1)
    // and (x2,y2) must be in a half plane that does not meet the cut of atan2.
    // The angle is always obtained from the dot and cross products, also when
    // y1 and y2 have the same sign (it may be O(1) when the end points of the
    // segments nearly touch).
    LK_ASSERT(
      ( abs(y1) > tau_y || x1 > tau_x ) && ( abs(y2) > tau_y || x2 > tau_x ),
      "Angle::build, ambiguous angle (probable intersection)" <<
      "\nx1 = " << x1 << "\ny1 = " << y1 <<
      "\nx2 = " << x2 << "\ny2 = " << y2 <<
      "\nP1 = " << P1[0] << " " << P1[1] << " " << P1[2] <<
      "\nP2 = " << P2[0] << " " << P2[1] << " " << P2[2] <<
      "\nQ1 = " << Q1[0] << " " << Q1[1] << " " << Q1[2] <<
      "\nQ2 = " << Q2[0] << " " << Q2[1] << " " << Q2[2]
    );

    x = x1*x2+y1*y2;
    y = x1*y2-y1*x2;

    LK_ASSERT(
      std::isfinite(x) && std::isfinite(y),
      "Angle::build, found non-finite value(s): x = " << x << "\ny = " << y
    );

    s = ( y > 0 || (y == 0 && x < 0)) ? 1 : -1; // s(x,y)
    {
      // sigma counts a crossing of the negative x axis: it needs the half
      // planes of (x1,y1) and (x2,y2) to be opposite (s1*s2 > 0) and the
      // quadrant sign s of the product to disagree with s1.
      int_type const s1 = y1 < 0 ? 1 : -1;
      int_type const s2 = y2 > 0 ? 1 : -1;
      sigma = ( s1*s2 > 0 && s1*s < 0 ) ? s1 : 0;
    }

    // R = fl(sqrt(x1^2+y1^2)), R' = fl(sqrt(x2^2+y2^2)) (Corollary A.2, n=2)
    real_type const R1 = std::sqrt( x1*x1 + y1*y1 );
    real_type const R2 = std::sqrt( x2*x2 + y2*y2 );

    // min{R,R'} > delta' u (a NaN fails the test), see Lemma A.9
    constexpr real_type du = delta_p * u_round;
    LK_ASSERT(
      R1 > du && R2 > du,
      "Angle::build, segments too close!\nR1 = " << R1 << " R2 = " << R2
    );

    // error bound in units of u (Lemma A.9):
    //   eps = 2.829 + d'/sqrt(R^2-(d'u)^2) + d'/sqrt(R'^2-(d'u)^2)
    // R^2-(d'u)^2 is evaluated as (R-d'u)(R+d'u), which is the same quantity
    // without cancellation near the threshold. For larger radii see upper_ratio.
    e = up( up(c_sum + upper_ratio(R1)) + upper_ratio(R2) );

  }

  // ------------------------------------------------------------------------

  /*\
   |   ___ _        _             _
   |  | _ |_)__ _  /_\  _ _  __ _| |___
   |  | _ \ / _` |/ _ \| ' \/ _` | / -_)
   |  |___/_\__, /_/ \_\_||_\__, |_\___|
   |        |___/           |___/
  \*/

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::combine(
    T x, T y, int s, int_type turns, std::uint64_t integer_error, T error, bool subtract
  ) {
    // All rhs fields are passed by value, including for self-doubling.
    if ( subtract ) { y = -y; s = -s; }
    T nx = X*x - Y*y;
    T ny = X*y + Y*x;
    LK_ASSERT( nx != 0 || ny != 0, "BigAngle, null direction" );
    int const ns = ( ny > 0 || (ny == 0 && nx < 0) ) ? 1 : -1;
    auto next = checked_turns( SIGMA, turns, subtract );
    if ( S == s && S != ns ) next = checked_turns( next, ns, true );
    detail::scale(nx,ny);
    LK_ASSERT( ny != 0 || ns == (nx < 0 ? 1 : -1), "BigAngle, sign lost in rescaling" );

    // Reserve room and update the error before publishing the new angle.
    // On failure add_error leaves both fields unchanged.
    T const E = up( up(error+c_sum) + R );
    bool const ok = add_error( I, R, integer_error, E );
    LK_ASSERT( ok, "BigAngle, Out of tolerance!" );
    X = nx;
    Y = ny;
    S = ns;
    SIGMA = next;
    return *this;
  }

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::operator += ( BigAngle<T> const & rhs ) {
    return combine( rhs.X, rhs.Y, rhs.S, rhs.SIGMA, rhs.I, rhs.R, false );
  }

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::operator -= ( BigAngle<T> const & rhs ) {
    return combine( rhs.X, rhs.Y, rhs.S, rhs.SIGMA, rhs.I, rhs.R, true );
  }

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::operator += ( Angle<T> const & rhs ) {
    return combine( rhs.x, rhs.y, rhs.s, rhs.sigma, 0, rhs.e, false );
  }

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::operator -= ( Angle<T> const & rhs ) {
    return combine( rhs.x, rhs.y, rhs.s, rhs.sigma, 0, rhs.e, true );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  T
  BigAngle<T>::principal_angle() const {
    // atan2(-0,x) would select -pi for x < 0, whereas s uses (-pi,pi].
    return std::atan2( Y == 0 ? T(0) : Y, X );
  }

  template <std::floating_point T>
  void
  BigAngle<T>::checkSigma() const {
    real_type angle = principal_angle();
    real_type err   = getError();
    LK_ASSERT(
      abs(angle) <= err*std::numbers::pi_v<real_type>/2,
      "BigAngle::checkSigma()\nangle = " << angle <<
      "\nerror = " << err <<
      "\nX = " << X <<
      "\nY = " << Y
    );
  }

  template <std::floating_point T>
  typename BigAngle<T>::real_type
  BigAngle<T>::getAngle() const {
    return principal_angle()+(2*real_type(SIGMA))*std::numbers::pi_v<real_type>;
  }

  template <std::floating_point T>
  typename BigAngle<T>::real_type
  BigAngle<T>::getFraction() const {
    return principal_angle()/(2*std::numbers::pi_v<real_type>)+real_type(SIGMA);
  }

  // ------------------------------------------------------------------------
  /*\
   |   _    _      _   _           _  _            _
   |  | |  (_)_ _ | |_(_)_ _  __ _| \| |_  _ _ __ | |__  ___ _ _
   |  | |__| | ' \| / / | ' \/ _` | .` | || | '  \| '_ \/ -_) '_|
   |  |____|_|_||_|_\_\_|_||_\__, |_|\_|\_,_|_|_|_|_.__/\___|_|
   |                         |___/
  \*/

  template <std::floating_point T>
  LinkingNumber<T>::LinkingNumber( unsigned tot_curve )
  : numThread( default_threads() )
  {
    curves.resize( tot_curve );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::setup( unsigned tot_curve ) {
    curves.clear();
    curves.resize( tot_curve );
    numThread = default_threads();
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::set_num_threads( unsigned n ) noexcept {
    numThread = n == 0 ? default_threads() : n;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::check_pair(
    unsigned         i_curve,
    unsigned         j_curve,
    std::string_view who
  ) const {
    LK_ASSERT(
      i_curve < curves.size() && j_curve < curves.size(),
      "LinkingNumber::" << who << "( " << i_curve << ", " << j_curve << " )\n" <<
      "arguments must be in [0," << curves.size() << ")"
    );
    LK_ASSERT(
      i_curve != j_curve,
      "LinkingNumber::" << who << "( " << i_curve << ", " << j_curve << " )\n" <<
      "a curve cannot be linked with itself; use writhe"
    );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::check_curve( unsigned ncurve, std::string_view who ) const {
    LK_ASSERT(
      ncurve < curves.size(),
      "LinkingNumber::" << who << ": curve index " << ncurve <<
      " out of range, must be in [0," << curves.size() << ")"
    );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::reset( unsigned ncurve, unsigned reserve_pnts ) {
    check_curve( ncurve, "reset" );
    curves[ncurve].clear();
    if ( reserve_pnts > 0 ) curves[ncurve].reserve(reserve_pnts);
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::init_curve(
    unsigned  ncurve,
    real_type x,
    real_type y,
    real_type z
  ) {
    check_curve( ncurve, "init_curve" );
    CURVE & cur = curves[ncurve];
    cur.clear();
    Segment S;
    S.P1 = { x, y, z };
    cur.push_back( S );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::add_point(
    unsigned  ncurve,
    real_type x,
    real_type y,
    real_type z,
    int_type  weight
  ) {
    check_curve( ncurve, "add_point" );
    CURVE & cur = curves[ncurve];

    if ( !cur.empty() ) {
      Segment & S = cur.back();
      S.P2     = { x, y, z };
      S.weight = weight;
    }
    // new open segment, weight 0 until the next point (or close_curve)
    Segment S1;
    S1.P1 = { x, y, z };
    cur.push_back( S1 );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::close_curve( unsigned ncurve, int_type weight ) {
    check_curve( ncurve, "close_curve" );
    CURVE & cur = curves[ncurve];
    LK_ASSERT(
      !cur.empty(),
      "LinkingNumber::close_curve( " << ncurve << " ), curve is empty"
    );
    Segment & S = cur.back();
    S.P2     = cur.front().P1;
    S.weight = weight;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::add_segment(
    unsigned  ncurve,
    real_type x1,
    real_type y1,
    real_type z1,
    real_type x2,
    real_type y2,
    real_type z2,
    int_type  weight
  ) {
    check_curve( ncurve, "add_segment" );
    Segment S;
    S.weight = weight;
    S.P1     = { x1, y1, z1 };
    S.P2     = { x2, y2, z2 };
    curves[ncurve].push_back(S);
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::add_curve(
    unsigned                i_curve,
    std::span<Vec3<T> const> pnts
  ) {
    reset( i_curve, static_cast<unsigned>(pnts.size()) );
    if ( pnts.empty() ) return;
    init_curve( i_curve, pnts[0][0], pnts[0][1], pnts[0][2] );
    for ( std::size_t i = 1; i < pnts.size(); ++i )
      add_point( i_curve, pnts[i][0], pnts[i][1], pnts[i][2], 1 );
    close_curve( i_curve );
  }

  template <std::floating_point T>
  void
  LinkingNumber<T>::add_curve(
    unsigned        i_curve,
    real_type const a[][3],
    unsigned        a_size
  ) {
    reset( i_curve, a_size );
    if ( a_size == 0 ) return;
    init_curve( i_curve, a[0][0], a[0][1], a[0][2] );
    for ( unsigned i = 1; i < a_size; ++i )
      add_point( i_curve, a[i][0], a[i][1], a[i][2], 1 );
    close_curve( i_curve );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::eval_row(
    Vec3<T> const & P1,
    Vec3<T> const & P2,
    CURVE   const & curve,
    BigAngle<T>   & out_angle
  ) const {
    Angle<T> angle;
    out_angle.init();
    for ( Segment const & Q : curve ) {
      int_type const w = Q.weight;
      if ( w == 0 ) continue;
      angle.build( P1, P2, Q.P1, Q.P2 );
      add_weighted( out_angle, angle, w );
    }
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::eval_rows(
    std::size_t   istart,
    std::size_t   nstep,
    CURVE const & curveA,
    CURVE const & curveB,
    BigAngle<T> & out_angle
  ) const {
    out_angle.init();
    for ( std::size_t i = istart; i < curveA.size(); i += nstep ) {
      Segment const & S = curveA[i];
      int_type const w = S.weight;
      if ( w != 0 ) {
        BigAngle<T> tmp_angle;
        eval_row( S.P1, S.P2, curveB, tmp_angle );
        add_weighted( out_angle, tmp_angle, w );
      }
    }
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  int
  LinkingNumber<T>::eval( unsigned i_curve, unsigned j_curve ) const {
    int_type  lk;
    real_type fraction;
    evaluate( i_curve, j_curve, lk, fraction );
    LK_ASSERT( abs(fraction) < real_type(0.5), "eval(...)\nerr = " << fraction );
    return lk;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::evaluate(
    unsigned   i_curve,
    unsigned   j_curve,
    int_type & lk,
    T        & fraction
  ) const {

    check_pair( i_curve, j_curve, "evaluate" );

    CURVE const & Ci = curves[i_curve];
    CURVE const & Cj = curves[j_curve];

    lk       = 0;
    fraction = 0;
    if ( Ci.empty() || Cj.empty() ) return; // no point

    BigAngle<T> total_angle;
    eval_rows( 0, 1, Ci, Cj, total_angle );

    lk = checked_link( total_angle );
    T const angular = total_angle.getError();
    fraction = angular == 0 ? 0 : up( angular / (2*down(std::numbers::pi_v<T>)) );
    ++_lk_computed;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  typename LinkingNumber<T>::int_type
  LinkingNumber<T>::eval_mt( unsigned i_curve, unsigned j_curve ) const {

    check_pair( i_curve, j_curve, "eval_mt" );

    CURVE const & Ci = curves[i_curve];
    CURVE const & Cj = curves[j_curve];

    if ( Ci.empty() || Cj.empty() ) return 0; // no point

    unsigned const nt = std::max( 1u, numThread );
    std::vector<BigAngle<T>> partial_big_angle( nt );

    run_workers( nt, [&]( unsigned t ) {
      eval_rows( t, nt, Ci, Cj, partial_big_angle[t] );
    } );

    for ( unsigned t = 1; t < nt; ++t )
      partial_big_angle[0] += partial_big_angle[t];

    int const lk = checked_link( partial_big_angle[0] );
    ++_lk_computed;
    return lk;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::evals(
    std::span<unsigned const> i_curve,
    std::span<unsigned const> j_curve,
    std::span<int_type>       mat
  ) const {
    std::size_t const ni = i_curve.size();
    std::size_t const nj = j_curve.size();
    if ( ni == 0 || nj == 0 ) return; // trivial case
    LK_ASSERT(
      mat.size() >= ni*nj,
      "LinkingNumber::evals, output has " << mat.size() <<
      " entries, " << ni*nj << " needed"
    );
    for ( std::size_t i = 0; i < ni; ++i )
      for ( std::size_t j = 0; j < nj; ++j )
        LK_ASSERT(
          i_curve[i] != j_curve[j],
          "LinkingNumber::evals( ... )\nentry (" << i << "," << j << ") asks for curve " <<
          i_curve[i] << " against itself; a curve cannot be linked with itself, use writhe"
        );
    std::size_t const ntask = ni*nj;
    unsigned    const nt    = static_cast<unsigned>(
      std::min<std::size_t>( std::max( 1u, numThread ), ntask )
    );
    std::atomic<std::size_t> next{0};
    run_workers( nt, [&]( unsigned ) {
      for ( std::size_t k; (k = next.fetch_add(1)) < ntask; )
        mat[k] = eval( i_curve[k%ni], j_curve[k/ni] ); // mat[i+j*ni]
    } );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::writhe_row(
    std::size_t     i_skip,
    Vec3<T> const & P1,
    Vec3<T> const & P2,
    CURVE   const & curve,
    BigAngle<T>   & out_angle
  ) const {
    Angle<T> angle;
    out_angle.init();
    std::size_t const n = curve.size();
    // An unordered pair contributes twice. Incidence is geometric, even
    // when several components or arbitrarily ordered edges share a slot.
    for ( std::size_t k = i_skip+1; k < n; ++k ) {
      Segment const & Q = curve[k];
      int_type const w = Q.weight;
      if ( w == 0 ) continue;
      if ( P1 == Q.P1 || P1 == Q.P2 || P2 == Q.P1 || P2 == Q.P2 ) continue;
      angle.build( P1, P2, Q.P1, Q.P2 );
      add_weighted( out_angle, angle, w );
    }
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  LinkingNumber<T>::writhe_rows(
    std::size_t   istart,
    std::size_t   nstep,
    CURVE const & curve,
    BigAngle<T> & out_angle
  ) const {
    out_angle.init();
    for ( std::size_t i = istart; i < curve.size(); i += nstep ) {
      Segment const & S = curve[i];
      int_type const w = S.weight;
      if ( w != 0 ) {
        BigAngle<T> tmp_angle;
        writhe_row( i, S.P1, S.P2, curve, tmp_angle );
        add_weighted( out_angle, tmp_angle, w );
      }
    }
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  typename LinkingNumber<T>::real_type
  LinkingNumber<T>::writhe( unsigned i_curve, real_type & err ) const {
    LK_ASSERT(
      i_curve < curves.size(),
      "LinkingNumber::writhe( " << i_curve << " )\n" <<
      "argument must be in [0," << curves.size() << ")"
    );

    CURVE const & C = curves[i_curve];

    err = 0;
    if ( C.empty() ) return 0; // no point

    BigAngle<T> total_angle;
    writhe_rows( 0, 1, C, total_angle );

    return finish_writhe( total_angle, err );
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  typename LinkingNumber<T>::real_type
  LinkingNumber<T>::writhe_mt( unsigned i_curve, real_type & err ) const {
    LK_ASSERT(
      i_curve < curves.size(),
      "LinkingNumber::writhe_mt( " << i_curve << " )\n" <<
      "argument must be in [0," << curves.size() << ")"
    );

    CURVE const & C = curves[i_curve];

    err = 0;
    if ( C.empty() ) return 0; // no point

    unsigned const nt = std::max( 1u, numThread );
    std::vector<BigAngle<T>> partial_big_angle( nt );

    run_workers( nt, [&]( unsigned t ) {
      writhe_rows( t, nt, C, partial_big_angle[t] );
    } );

    for ( unsigned t = 1; t < nt; ++t )
      partial_big_angle[0] += partial_big_angle[t];

    return finish_writhe( partial_big_angle[0], err );
  }

  // explicit instantiation
  template class Angle<float>;
  template class Angle<double>;
  template class Angle<long double>;

  template class BigAngle<float>;
  template class BigAngle<double>;
  template class BigAngle<long double>;

  template class LinkingNumber<float>;
  template class LinkingNumber<double>;
  template class LinkingNumber<long double>;

}
