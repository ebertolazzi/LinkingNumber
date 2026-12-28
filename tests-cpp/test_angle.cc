// LK::Angle (build) and LK::BigAngle (init, +=, -= with Angle and BigAngle,
// getSigma/getError/getAngle/getFraction/checkSigma, operator<<).
#include "linking_number.hh"
#include "check.hh"
#include "fixtures.hh"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <sstream>
#include <vector>

namespace {

  template <typename T> using V3 = LK::Vec3<T>;
  template <typename T> V3<T> v3( T a, T b, T c ) { return V3<T>{ a, b, c }; }
  using fx::LD;
  using fx::pi;

  // pair of segments P1P2 (z<0 slab) and Q1Q2 (z>0 slab): always disjoint
  template <typename T>
  struct SegPair { V3<T> P1, P2, Q1, Q2; };

  template <typename T>
  SegPair<T>
  random_pair( lktest::Lcg & rng ) {
    auto u = [&]( double lo, double hi ) { return T( rng.uniform( lo, hi ) ); };
    SegPair<T> s;
    s.P1 = { u(-1,1), u(-1,1), u(-1,-0.2) };
    s.P2 = { u(-1,1), u(-1,1), u(-1,-0.2) };
    s.Q1 = { u(-1,1), u(-1,1), u( 0.2,1) };
    s.Q2 = { u(-1,1), u(-1,1), u( 0.2,1) };
    return s;
  }

  template <typename T>
  LK::Angle<T>
  build( SegPair<T> const & s ) {
    LK::Angle<T> a;
    a.build( s.P1, s.P2, s.Q1, s.Q2 );     // std::array converts to span<T const,3>
    return a;
  }

  template <typename T>
  std::array<LD,3> ld( V3<T> const & v ) { return { LD(v[0]), LD(v[1]), LD(v[2]) }; }

  // closed pair-of-polygons accumulated by hand: rows of BigAngle, as the library does
  template <typename T>
  void
  accumulate( fx::Poly<T> const & A, fx::Poly<T> const & B, LK::BigAngle<T> & total, bool use_rows ) {
    total.init();
    LK::Angle<T> ang;
    for ( std::size_t i = 0; i < A.size(); ++i ) {
      V3<T> const & P1 = A[i], & P2 = A[(i+1)%A.size()];
      LK::BigAngle<T> row;
      row.init();
      for ( std::size_t j = 0; j < B.size(); ++j ) {
        ang.build( P1, P2, B[j], B[(j+1)%B.size()] );
        if ( use_rows ) row   += ang;
        else            total += ang;
      }
      if ( use_rows ) total += row;
    }
  }

}

TEST_CASE_FP( bigangle_init_and_defaults ) {
  LK::BigAngle<T> a;                          // default constructed
  CHECK_EQ( a.getSigma(), 0 );
  CHECK_EQ( a.getError(), T(0) );
  a.init();
  CHECK_EQ( a.getSigma(), 0 );
  CHECK_EQ( a.getError(), T(0) );
  CHECK_EQ( a.getAngle(), T(0) );
  CHECK_EQ( a.getFraction(), T(0) );
  CHECK_NOTHROW( a.checkSigma() );
  std::ostringstream os;
  os << a;
  CHECK_EQ( os.str(), std::string("X = 1 Y = 0 SIGMA = 0 S = -1 I = 0 R = 0") );
  // operator<< returns the stream (chainable)
  std::ostringstream os2;
  (os2 << a << '|') << a;
  CHECK( os2.str().find('|') != std::string::npos );
}

TEST_CASE_FP( bigangle_init_resets ) {
  lktest::Lcg rng(7);
  LK::BigAngle<T> a;
  a.init();
  for ( int k = 0; k < 10; ++k ) a += build( random_pair<T>(rng) );
  CHECK( a.getError() > 0 );
  a.init();
  CHECK_EQ( a.getSigma(), 0 );
  CHECK_EQ( a.getError(), T(0) );
  CHECK_EQ( a.getAngle(), T(0) );
  std::ostringstream os;
  os << a;
  CHECK_EQ( os.str(), std::string("X = 1 Y = 0 SIGMA = 0 S = -1 I = 0 R = 0") );
}

// Angle::build against an independent quadrature of the Gauss integral on the pair
// of segments:  getFraction() = L_pair  (the full linking number is the sum of them)
TEST_CASE_FP( angle_build_matches_gauss_integral ) {
  lktest::Lcg rng(2024);
  T const u = LK::Constants<T>::u_round;            // unit roundoff, the unit of the error bounds
  int const npairs = std::is_same_v<T,float> ? 60 : 120;
  for ( int k = 0; k < npairs; ++k ) {
    SegPair<T> s = random_pair<T>( rng );
    LK::BigAngle<T> b;
    b.init();
    LK::Angle<T> const a = build( s );
    b += a;
    LD const ref  = fx::gauss_segments( ld(s.P1), ld(s.P2), ld(s.Q1), ld(s.Q2) );  // fraction of a turn
    LD const err  = LD(b.getError())/(2*pi);                                       // certified error
    // |getFraction - ref| <= certified error + quadrature error (~1e-9 here)
    CHECK_NEAR( b.getFraction(), ref, err + 1e-8L );
    CHECK_NEAR( b.getAngle(), 2*pi*ref, LD(b.getError()) + 1e-7L );
    CHECK( b.getError() > 2.8*u );              // at least c1 = 2.829 units
    CHECK( b.getError() < 1e4*u );              // separated segments: bounded
    CHECK_EQ( b.getSigma(), 0 );                // |angle| < pi for a single pair
    // a -= gives the opposite
    LK::BigAngle<T> m;
    m.init();
    m -= a;
    CHECK_NEAR( m.getFraction(), -ref, err + 1e-8L );
    CHECK_NEAR( m.getAngle(), -2*pi*ref, LD(m.getError()) + 1e-7L );
  }
}

TEST_CASE_FP( angle_symmetries ) {
  // swapping the roles of the two segments does not change the Gauss integral;
  // reversing one segment flips the sign
  lktest::Lcg rng(99);
  for ( int k = 0; k < 60; ++k ) {
    SegPair<T> s = random_pair<T>( rng );
    LK::Angle<T> a1, a2, a3;
    a1.build( s.P1, s.P2, s.Q1, s.Q2 );
    a2.build( s.Q1, s.Q2, s.P1, s.P2 );   // swapped
    a3.build( s.P2, s.P1, s.Q1, s.Q2 );   // reversed P
    LK::BigAngle<T> b1, b2, b3;
    b1.init(); b2.init(); b3.init();
    b1 += a1; b2 += a2; b3 += a3;
    T const tol = b1.getError() + b2.getError();
    CHECK_NEAR( b1.getAngle(), b2.getAngle(), tol );
    CHECK_NEAR( b1.getAngle(), -b3.getAngle(), b1.getError() + b3.getError() );
  }
}

TEST_CASE_FP( bigangle_add_sub_inverse ) {
  lktest::Lcg rng(31);
  LK::BigAngle<T> acc;
  acc.init();
  std::vector<LK::Angle<T>> v;
  for ( int k = 0; k < 40; ++k ) v.push_back( build( random_pair<T>(rng) ) );
  for ( auto const & a : v ) acc += a;
  LD const total = acc.getAngle();
  T  const e1    = acc.getError();
  for ( auto const & a : v ) acc -= a;          // back to zero
  CHECK_EQ( acc.getSigma(), 0 );
  CHECK_NEAR( acc.getAngle(), 0, acc.getError() );
  CHECK_NOTHROW( acc.checkSigma() );
  CHECK( acc.getError() > e1 );                // errors only grow
  CHECK( std::fabs(total) <= 40*pi );
}

TEST_CASE_FP( bigangle_error_is_monotone ) {
  lktest::Lcg rng(5);
  LK::BigAngle<T> acc;
  acc.init();
  T prev = 0;
  for ( int k = 0; k < 200; ++k ) {
    if ( k%2 ) acc += build( random_pair<T>(rng) );
    else       acc -= build( random_pair<T>(rng) );
    CHECK( acc.getError() >= prev );
    prev = acc.getError();
  }
  // each operation adds at least c1 = 2.829 units of u
  CHECK( LD(prev) >= 200*2.829L*LK::Constants<T>::u_round*(1-1e-3L) );
  CHECK( LD(prev) <= 200*1e4L*LK::Constants<T>::u_round );
}

TEST_CASE_FP( bigangle_addition_commutes_and_associates ) {
  lktest::Lcg rng(17);
  for ( int rep = 0; rep < 20; ++rep ) {
    std::vector<LK::Angle<T>> v;
    for ( int k = 0; k < 8; ++k ) v.push_back( build( random_pair<T>(rng) ) );
    LK::BigAngle<T> fwd, bwd, h1, h2, joined, split;
    fwd.init(); bwd.init(); h1.init(); h2.init(); split.init();
    for ( std::size_t k = 0; k < 8; ++k )  fwd += v[k];
    for ( std::size_t k = 8; k-- > 0; )    bwd += v[k];
    for ( std::size_t k = 0; k < 4; ++k )  h1 += v[k];
    for ( std::size_t k = 4; k < 8; ++k )  h2 += v[k];
    joined = h1;
    joined += h2;                                   // BigAngle += BigAngle
    T const tol = fwd.getError() + bwd.getError() + joined.getError();
    CHECK_EQ( fwd.getSigma(), bwd.getSigma() );
    CHECK_NEAR( fwd.getAngle(), bwd.getAngle(), tol );
    CHECK_NEAR( fwd.getAngle(), joined.getAngle(), tol );
    CHECK_EQ( fwd.getSigma(), joined.getSigma() );
    // (h1 + h2) - h2 == h1 with BigAngle -= BigAngle
    LK::BigAngle<T> back = joined;
    back -= h2;
    CHECK_EQ( back.getSigma(), h1.getSigma() );
    CHECK_NEAR( back.getAngle(), h1.getAngle(), back.getError() + h1.getError() );
    // h1 - h2 == -(h2 - h1)
    LK::BigAngle<T> d12 = h1, d21 = h2;
    d12 -= h2;
    d21 -= h1;
    CHECK_NEAR( d12.getAngle(), -d21.getAngle(), d12.getError() + d21.getError() );
    // 0 += x  and  0 -= x
    LK::BigAngle<T> z1, z2;
    z1.init(); z2.init();
    z1 += h1;
    z2 -= h1;
    CHECK_NEAR( z1.getAngle(), h1.getAngle(), z1.getError() + h1.getError() );
    CHECK_NEAR( z1.getAngle(), -z2.getAngle(), z1.getError() + z2.getError() );
    // error of a sum is at least the sum of the errors
    CHECK( LD(joined.getError()) >= LD(h1.getError()) + LD(h2.getError()) - 4*LD(LK::Constants<T>::u_round) );
  }
}

// Full accumulation over two closed curves: the integer part is the linking number
TEST_CASE_FP( bigangle_accumulates_linking_number ) {
  int const n = 48;
  auto A = fx::ring<T>( 0, 0, 0, 1, fx::Plane::XY, n );
  auto B = fx::ring<T>( 1, 0, 0, 1, fx::Plane::XZ, n );
  LK::BigAngle<T> flat, rows, rev;
  accumulate( A, B, flat, false );
  accumulate( A, B, rows, true );
  accumulate( B, A, rev,  false );
  CHECK_EQ( flat.getSigma(), -1 );               // right handed convention: see test_lk
  CHECK_EQ( rows.getSigma(), -1 );
  CHECK_EQ( rev.getSigma(),  -1 );               // L(A,B) = L(B,A)
  CHECK_NEAR( flat.getFraction(), -1, flat.getError()/(2*pi) );
  CHECK_NEAR( rows.getFraction(), -1, rows.getError()/(2*pi) );
  CHECK_NEAR( flat.getAngle(), -2*pi, flat.getError() );
  CHECK_NOTHROW( flat.checkSigma() );
  CHECK_NOTHROW( rows.checkSigma() );
  // error budget: n^2 pairs, each contributes at least c1 and a bounded amount
  LD const u = LK::Constants<T>::u_round;
  CHECK( LD(flat.getError()) >= LD(n)*n*2.829L*u*(1-1e-3L) );
  CHECK( LD(flat.getError()) < 1 );              // certified: far below one turn
  // subtracting everything back with BigAngle -= BigAngle
  LK::BigAngle<T> z = rows;
  z -= rows;
  CHECK_EQ( z.getSigma(), 0 );
  CHECK_NEAR( z.getAngle(), 0, z.getError() );
  // unlinked pair
  auto C = fx::ring<T>( 5, 0, 0, 1, fx::Plane::XZ, n );
  LK::BigAngle<T> zero;
  accumulate( A, C, zero, false );
  CHECK_EQ( zero.getSigma(), 0 );
  CHECK_NEAR( zero.getFraction(), 0, zero.getError()/(2*pi) + 1e-6L );
  CHECK_NOTHROW( zero.checkSigma() );
}

TEST_CASE_FP( bigangle_checkSigma_throws_on_inconsistent_state ) {
  // after accumulating a non integral quantity (open curve) the residual angle is
  // far above the certified error: checkSigma must refuse
  int const n = 48;
  auto A = fx::ring<T>( 0, 0, 0, 1, fx::Plane::XY, n );
  auto B = fx::ring<T>( 1, 0, 0, 1, fx::Plane::XZ, n );
  LK::BigAngle<T> open;
  open.init();
  LK::Angle<T> ang;
  for ( std::size_t i = 0; i < A.size(); ++i )                 // all edges of A ...
    for ( std::size_t j = 0; j+1 < B.size(); ++j ) {            // ... but B misses one edge
      ang.build( A[i], A[(i+1)%A.size()], B[j], B[j+1] );
      open += ang;
    }
  CHECK_THROWS_WITH( open.checkSigma(), "checkSigma" );
}

// Regression: P2-Q2 and P1-Q1 nearly touch, so the angle is O(1) although the
// computed y1,y2 have the same sign (the old code returned 0 for these inputs):
// P1=(0,0,0) P2=(1,1,0) Q1=(0,0,1) Q2=(h,-h,0), exact angle +-pi/4 (sign of h)
TEST_CASE_FP( angle_build_nearly_touching_endpoints ) {
  T const h0 = std::is_same_v<T,float> ? std::ldexp( T(1), -40 ) : std::ldexp( T(1), -80 );
  V3<T> const P1{0,0,0}, P2{1,1,0}, Q1{0,0,1};
  for ( T const sg : { T(1), T(-1) } ) {
    T const h = sg*h0;
    V3<T> const Q2{ h, -h, 0 };
    LK::Angle<T> a;
    CHECK_NOTHROW( a.build( P1, P2, Q1, Q2 ) );
    LK::BigAngle<T> b;
    b.init();
    b += a;
    CHECK_EQ( b.getSigma(), 0 );
    CHECK_NEAR( b.getAngle(), sg*pi/4, LD(b.getError()) );
    CHECK( LD(std::fabs(b.getAngle())) > 0.5L );  // far from the old answer, 0
    // reversing Q gives the opposite angle, reversing P too gives the same one
    LK::Angle<T> r, rr;
    r.build( P1, P2, Q2, Q1 );
    rr.build( P2, P1, Q2, Q1 );
    LK::BigAngle<T> br, brr;
    br.init(); brr.init();
    br += r; brr += rr;
    CHECK_NEAR( br.getAngle(), -sg*pi/4, LD(br.getError()) );
    CHECK_NEAR( brr.getAngle(), sg*pi/4, LD(brr.getError()) );
  }
}

TEST_CASE_FP( angle_build_errors ) {
  // crossing segments: uncertifiable
  LK::Angle<T> a;
  V3<T> const P1{0,0,0}, P2{2,0,0}, Q1{1,0,-1}, Q2{1,0,1};
  CHECK_THROWS( a.build( P1, P2, Q1, Q2 ) );
  // coplanar crossing in the plane
  V3<T> const R1{1,-1,0}, R2{1,1,0};
  CHECK_THROWS( a.build( P1, P2, R1, R2 ) );
  // Shared endpoints are outside the certified buildAngle domain.
  CHECK_THROWS( a.build( P1, P2, P1, P2 ) );
  CHECK_THROWS( a.build( P1, P2, P2, R1 ) );
  // non finite coordinates are rejected, not silently propagated
  T const nan = std::numeric_limits<T>::quiet_NaN();
  T const inf = std::numeric_limits<T>::infinity();
  CHECK_THROWS( a.build( v3<T>(nan,0,0), P2, Q1, Q2 ) );
  CHECK_THROWS( a.build( P1, P2, v3<T>(0,nan,5), Q2 ) );
  CHECK_THROWS( a.build( P1, P2, v3<T>(inf,0,5), Q2 ) );
  CHECK_THROWS( a.build( P1, v3<T>(0,0,-inf), Q1, Q2 ) );
  // segments much closer than the certified resolution: "too close"
  T const tiny = std::numeric_limits<T>::epsilon()*std::numeric_limits<T>::epsilon();
  CHECK_THROWS( a.build( P1, P2, v3<T>(1,tiny,tiny), v3<T>(1,tiny,1) ) );
  // well separated segments are fine
  CHECK_NOTHROW( a.build( P1, P2, v3<T>(0,1,1), v3<T>(0,1,2) ) );
}

TEST_CASE_FP( angle_error_near_radius_guard ) {
  // Orthogonal segments separated by z. Both computed radii are close
  // to sqrt(2)*z, so this exercises the small-radius estimator.
  T const u = LK::Constants<T>::u_round;
  LK::Angle<T> a;
  auto build_at = [&]( T z ) {
    a.build( v3<T>(-1,0,0), v3<T>(1,0,0), v3<T>(0,-1,z), v3<T>(0,1,z) );
  };
  CHECK_THROWS_WITH( build_at(32*u), "too close" );
  build_at(40*u); // above the guard, but not enough for certification
  LK::BigAngle<T> b;
  CHECK_THROWS_WITH( b += a, "Out of tolerance" );
  CHECK_EQ( b.getError(), T(0) );
  CHECK_EQ( b.getAngle(), T(0) );
  build_at(96*u);
  b += a;
  CHECK( b.getError() > T(0.8) && b.getError() < T(1) );
  CHECK_NEAR( std::abs(b.getAngle()), pi, b.getError() );
}

TEST_CASE_FP( bigangle_64_bit_turn_count ) {
  // Binary32 exhausts its angular budget before reaching 32-bit turns.
  if constexpr ( std::numeric_limits<T>::digits < 53 ) return;
  LK::Angle<T> a;
  a.build( v3<T>(0,0,0), v3<T>(1,0,0), v3<T>(0,0,1), v3<T>(0,1,1) );
  LK::BigAngle<T> b;
  b += a; // -pi/12
  for ( int i = 1; i <= 36; ++i ) {
    T const prior = b.getError();
    b += b;
    CHECK( b.getError() >= 2*prior );
    CHECK_NEAR( b.getAngle(), -std::ldexp(pi/12,i), b.getError() );
  }
  CHECK_EQ( b.getSigma(), -2863311531LL );
  b -= b;
  CHECK_EQ( b.getSigma(), 0 );
  CHECK_NEAR( b.getAngle(), 0, b.getError() );
}

TEST_CASE_FP( bigangle_overflow_of_error_budget ) {
  // I > I_max: "out of tolerance" must be signalled instead of returning an
  // uncertified answer.  I_max = pi/(2u) ~ 2.6e7 for float, unreachable for the others.
  if constexpr ( !std::is_same_v<T,float> ) return;
  else {
    lktest::Lcg rng(11);
    LK::Angle<T> const a = build( random_pair<T>(rng) );
    LK::BigAngle<T> aged;
    aged.init();
    T const target = T( 0.55L * LD(LK::Constants<T>::I_max) * LK::Constants<T>::u_round );
    long guard = 0;
    while ( aged.getError() < target && ++guard < 20000000L ) aged += a;
    CHECK( guard < 20000000L );
    
    LK::BigAngle<T> t1 = aged, t2 = aged, t3 = aged, t4 = aged;
    LK::BigAngle<T> const twin = aged;
    CHECK_THROWS_WITH( t1 += twin, "Out of tolerance" );
    CHECK_THROWS_WITH( t2 -= twin, "Out of tolerance" );
    long n3 = 0, n4 = 0;
    try { for ( ; n3 < 20000000L; ++n3 ) t3 += a; } catch ( LK::Error const & ) {}
    try { for ( ; n4 < 20000000L; ++n4 ) t4 -= a; } catch ( LK::Error const & ) {}
    CHECK( n3 < 20000000L );                       // += Angle throws before running away
    CHECK( n4 < 20000000L );                       // -= Angle too
    CHECK( n3 > 1000 && n4 > 1000 );
  }
}

LKT_MAIN( "test_angle" )

// ---- detail::scale: normalisation by a common power of two ------------------

TEST_CASE_FP( scale_normalises_the_larger_component ) {
  using LK::detail::scale;
  T const mn = std::numeric_limits<T>::min(), mx = std::numeric_limits<T>::max();
  // both nonzero: common factor 2^-k, larger mantissa in [1/2,1), ratio unchanged
  for ( int k : { -40, -3, 0, 5, 60 } ) {
    T x = std::ldexp( T(1.5), k ), y = std::ldexp( T(-0.75), k-4 );
    scale( x, y );
    CHECK_EQ( x, T(0.75) );
    CHECK_EQ( y, T(-0.75)/32 );
  }
  // one component exactly zero: the other one is normalised on its own,
  // also when its exponent is negative (frexp gives exponent 0 for the zero)
  for ( T v : { T(0.001), mn, std::numeric_limits<T>::denorm_min(), T(3.5), mx, T(0.25), T(1) } ) {
    for ( T sg : { T(1), T(-1) } ) {
      T x = sg*v, y = 0;
      scale( x, y );
      CHECK( std::fabs(x) >= T(0.5) && std::fabs(x) < T(1) );
      CHECK_EQ( std::signbit(x), sg < 0 );
      CHECK_EQ( y, T(0) );
      T u = 0, w = sg*v;
      scale( u, w );
      CHECK( std::fabs(w) >= T(0.5) && std::fabs(w) < T(1) );
      CHECK_EQ( std::signbit(w), sg < 0 );
      CHECK_EQ( u, T(0) );
    }
  }
  { T x = 0, y = 0; scale( x, y ); CHECK_EQ( x, T(0) ); CHECK_EQ( y, T(0) ); }
  { T x = -0.0, y = 0; scale( x, y ); CHECK( std::signbit(x) ); CHECK( !std::signbit(y) ); }
}

TEST_CASE_FP( scale_keeps_long_quarter_turn_chains_alive ) {
  // Multiply (X,Y) by exact quarter turns of modulus r < 1, (0,r), then rescale,
  // as BigAngle does.  One component is always exactly zero: without the
  // normalisation the modulus decays as r^n and underflows to 0 (direction lost).
  T X = 1, Y = 0;
  T const r = T(0.25);
  for ( int n = 1; n <= 3000; ++n ) {
    T nx = -Y*r, ny = X*r;
    LK::detail::scale( nx, ny );
    X = nx; Y = ny;
    T const m = std::max( std::fabs(X), std::fabs(Y) );
    CHECK( m >= T(0.5) && m < T(1) );
    CHECK( X == 0 || Y == 0 );
    // direction after n quarter turns: 1, i, -1, -i, ...
    switch ( n % 4 ) {
    case 0: CHECK( X > 0 && Y == 0 ); break;
    case 1: CHECK( X == 0 && Y > 0 ); break;
    case 2: CHECK( X < 0 && Y == 0 ); break;
    default: CHECK( X == 0 && Y < 0 ); break;
    }
    if ( lktest::failures() > 0 ) break;
  }
}
