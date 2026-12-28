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

    real_type len_alpha = norm3(alpha);
    real_type len_beta  = norm3(beta);
    real_type len_gamma = norm3(gamma);
    real_type len_omega = norm3(omega);

    if ( len_alpha > 0 ) {
      alpha[0] /= len_alpha;
      alpha[1] /= len_alpha;
      alpha[2] /= len_alpha;
    }
    if ( len_beta > 0 ) {
      beta[0] /= len_beta;
      beta[1] /= len_beta;
      beta[2] /= len_beta;
    }
    if ( len_gamma > 0 ) {
      gamma[0] /= len_gamma;
      gamma[1] /= len_gamma;
      gamma[2] /= len_gamma;
    }
    if ( len_omega > 0 ) {
      omega[0] /= len_omega;
      omega[1] /= len_omega;
      omega[2] /= len_omega;
    }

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
      "found unormalized number(s):" <<
      "\nx1 = " << x1 <<
      "\ny1 = " << y1 <<
      "\nx2 = " << x2 <<
      "\ny2 = " << y2
    );

    // Even when y1 and y2 have the same sign the angle between (x1,y1) and
    // (x2,y2) is not necessarily null (it may be O(1) when the end points of
    // the segments nearly touch): x,y are always built from the dot and cross
    // products.  The tests below only reject configurations that cannot be
    // certified.
    if ( (y1 >= 0 && y2 >= 0) || (y1 <= 0 && y2 <= 0) ) {
      LK_ASSERT(
        x1 > u_epsi_x && x2 > u_epsi_x,
        "Angle::build, ambiguos angle\nx1 = " << x1 <<
        "\nx2 = " << x2 <<
        "\ny1 = " << y1 <<
        "\ny2 = " << y2 <<
        " (probable intersection)" <<
        "\nP1 = " << P1[0] << " " << P1[1] << " " << P1[2] <<
        "\nP2 = " << P2[0] << " " << P2[1] << " " << P2[2] <<
        "\nQ1 = " << Q1[0] << " " << Q1[1] << " " << Q1[2] <<
        "\nQ2 = " << Q2[0] << " " << Q2[1] << " " << Q2[2] <<
        "\nalpha = " << alpha[0] << " " << alpha[1] << " " << alpha[2] <<
        "\nbeta  = " << beta [0] << " " << beta [1] << " " << beta [2] <<
        "\ngamma = " << gamma[0] << " " << gamma[1] << " " << gamma[2] <<
        "\nomega = " << omega[0] << " " << omega[1] << " " << omega[2] <<
        "\nt1    = " << t1[0] << " " << t1[1] << " " << t1[2] <<
        "\nt2    = " << t2[0] << " " << t2[1] << " " << t2[2] <<
        "\ntmp   = " << tmp
      );
    } else {
      // check if (x1,y1) and (x2,y2) are acceptable
      LK_ASSERT(
        abs(y1) > u_epsi_y || x1 > u_epsi_x,
        "Angle::build, ambiguos angle\nx1 = " << x1 << "\ny1 = " << y1 <<
        "\n(probable intersection)"
      );
      LK_ASSERT(
        abs(y2) > u_epsi_y || x2 > u_epsi_x,
        "Angle::build, ambiguos angle\nx2 = " << x2 << "\ny2 = " << y2 <<
        "\n(probable intersection)"
      );
    }

    x = x1*x2+y1*y2;
    y = x1*y2-y1*x2;

    LK_ASSERT(
      std::isfinite(x) && std::isfinite(y),
      "Angle::build, found unormalized number(s): x = " << x << "\ny = " << y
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

    real_type R1 = std::hypot(x1,y1);
    real_type R2 = std::hypot(x2,y2);

    // check if point angle is far from the origin
    LK_ASSERT(
      181 <= real_type(I_max)*R1 && 181 <= real_type(I_max)*R2,
      "Angle::build, segments too close!\nR1 = " << R1 << " R2 = " << R2
    );

    {
      real_type c1 = real_type(2.829);
      real_type c2 = real_type(57.516);
      e = c1 + (c2/ R1 + c2/R2);
    }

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
  BigAngle<T>::operator += ( BigAngle const & rhs ) {
    // add angle
    real_type nx = X*rhs.X - Y*rhs.Y;
    real_type ny = X*rhs.Y + Y*rhs.X;
    SIGMA += rhs.SIGMA;

    // check sign if cross negative X axes
    int_type ns = ( ny > 0 || (ny == 0 && nx < 0) ) ? 1 : -1;
    if ( S*rhs.S > 0 && S*ns < 0 ) SIGMA -= ns;

    // scale to avoid overflow
    detail::scale(nx,ny);

    real_type c1 = real_type(2.829);
    real_type E  = real_type(R+rhs.R+c1);
    real_type fE = std::floor(E);

    I += rhs.I + static_cast<std::uint64_t>(fE);
    R  = E-fE;
    X  = nx;
    Y  = ny;
    S  = ns;

    LK_ASSERT( I <= I_max, "BigAngle::+=, Out of tolerance!" );
    return *this;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::operator -= ( BigAngle const & rhs ) {

    // add angle
    real_type nx = Y*rhs.Y + X*rhs.X;
    real_type ny = Y*rhs.X - X*rhs.Y;
    SIGMA -= rhs.SIGMA;

    // check sign if cross negative X axes
    int_type ns = ( ny > 0 || (ny == 0 && nx < 0) ) ? 1 : -1;
    if ( S*rhs.S < 0 && S*ns < 0 ) SIGMA -= ns;

    // scale to avoid overflow
    detail::scale(nx,ny);

    real_type c1 = real_type(2.829);
    real_type E  = real_type(R+rhs.R+c1);
    real_type fE = std::floor(E);

    I += rhs.I + static_cast<std::uint64_t>(fE);
    R  = E-fE;
    X  = nx;
    Y  = ny;
    S  = ns;

    LK_ASSERT( I <= I_max, "BigAngle::-=, Out of tolerance!" );
    return *this;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::operator += ( Angle<T> const & rhs ) {

    // add angle X0,Y0 with x,y
    real_type nx = X*rhs.x - Y*rhs.y;
    real_type ny = X*rhs.y + Y*rhs.x;
    SIGMA += rhs.sigma;

    // check sign and crossing of the negative X axis
    int_type ns = ( ny > 0 || (ny == 0 && nx < 0)) ? 1 : -1;
    if ( S*rhs.s > 0 && S*ns < 0 ) SIGMA -= ns;

    // rescale to avoid overflow
    detail::scale(nx,ny);

    real_type c1 = real_type(2.829);
    real_type E  = real_type(c1+rhs.e+R);
    real_type fE = std::floor(E);
    I += static_cast<std::uint64_t>(fE);
    R  = E-fE;
    X  = nx;
    Y  = ny;
    S  = ns;

    LK_ASSERT( I <= I_max, "BigAngle::operator +=, Out of tolerance!" );

    return *this;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  BigAngle<T> &
  BigAngle<T>::operator -= ( Angle<T> const & rhs ) {

    real_type nx = Y*rhs.y + X*rhs.x;
    real_type ny = Y*rhs.x - X*rhs.y;
    SIGMA -= rhs.sigma;

    // check sign and crossing of the negative X axis
    int_type ns = ( ny > 0 || (ny == 0 && nx < 0)) ? 1 : -1;
    if ( S*rhs.s < 0 && S*ns < 0 ) SIGMA -= ns;

    // rescale to avoid overflow
    detail::scale(nx,ny);

    real_type c1 = real_type(2.829);
    real_type E  = real_type(c1+rhs.e+R);
    real_type fE = std::floor(E);
    I += static_cast<std::uint64_t>(fE);
    R  = E-fE;
    X  = nx;
    Y  = ny;
    S  = ns;

    LK_ASSERT( I <= I_max, "BigAngle::operator -=, Out of tolerance!" );

    return *this;
  }

  // ------------------------------------------------------------------------

  template <std::floating_point T>
  void
  BigAngle<T>::checkSigma() const {
    real_type angle = std::atan2( Y, X );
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
    return std::atan2( Y, X )+real_type(2*SIGMA)*std::numbers::pi_v<real_type>;
  }

  template <std::floating_point T>
  typename BigAngle<T>::real_type
  BigAngle<T>::getFraction() const {
    return std::atan2( Y, X )/(2*std::numbers::pi_v<real_type>)+real_type(SIGMA);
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
      int_type w = Q.weight;
      if ( w == 0 ) continue;
      angle.build( P1, P2, Q.P1, Q.P2 );
      for (; w > 0; --w ) out_angle += angle;
      for (; w < 0; ++w ) out_angle -= angle;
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
      int_type w = S.weight;
      if ( w != 0 ) {
        BigAngle<T> tmp_angle;
        eval_row( S.P1, S.P2, curveB, tmp_angle );
        for (; w > 0; --w ) out_angle += tmp_angle;
        for (; w < 0; ++w ) out_angle -= tmp_angle;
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

    total_angle.checkSigma();
    ++_lk_computed;
    fraction = total_angle.getError() / (2*std::numbers::pi_v<real_type>);
    lk       = total_angle.getSigma();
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

    partial_big_angle[0].checkSigma();
    ++_lk_computed;
    return partial_big_angle[0].getSigma();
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
    // The last and the first edge (ignoring edges of weight 0, e.g. the open
    // tail left by `add_point`) are neighbours too when the former ends where
    // the latter starts, i.e. when the curve is closed: they share a vertex,
    // their contribution is zero and the angle of such a pair is ambiguous.
    std::size_t first = 0, last = n;
    while ( first < n && curve[first].weight == 0 ) ++first;
    while ( last > first && curve[last-1].weight == 0 ) --last;
    bool const closed = last > first + 2 && curve[last-1].P2 == curve[first].P1;
    std::size_t const cyc_a = first, cyc_b = last-1; // meaningful if `closed`
    for ( std::size_t k = 0; k < n; ++k ) {
      // skip the segment itself and its two neighbours
      if ( (k > i_skip ? k-i_skip : i_skip-k) < 2 ) continue;
      if ( closed &&
           ( (k == cyc_a && i_skip == cyc_b) || (k == cyc_b && i_skip == cyc_a) ) ) continue;
      Segment const & Q = curve[k];
      int_type w = Q.weight;
      if ( w == 0 ) continue;
      angle.build( P1, P2, Q.P1, Q.P2 );
      for (; w > 0; --w ) out_angle += angle;
      for (; w < 0; ++w ) out_angle -= angle;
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
      int_type w = S.weight;
      if ( w != 0 ) {
        BigAngle<T> tmp_angle;
        writhe_row( i, S.P1, S.P2, curve, tmp_angle );
        for (; w > 0; --w ) out_angle += tmp_angle;
        for (; w < 0; ++w ) out_angle -= tmp_angle;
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

    err = total_angle.getError();
    return total_angle.getFraction();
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

    err = partial_big_angle[0].getError();
    return partial_big_angle[0].getFraction();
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
