// LinkingNumber::writhe / writhe_mt.
//
// Wr(C) = (1/4pi) int int (r1-r2).(dr1 x dr2)/|r1-r2|^3 is
//   * 0 for planar curves, and for any curve equal to its mirror image,
//   * odd under mirror reflection, even under orientation reversal,
//   * invariant under rigid motions and scaling,
//   * 4 Wr when every edge has weight 2 (bilinear in the edge weights),
//   * additive on disjoint closed pieces: Wr(A u B) = Wr(A) + Wr(B) + 2 Lk(A,B)
// (for the last one the two polygons are stored consecutively in one curve).
#include "linking_number.hh"
#include "check.hh"
#include "fixtures.hh"

#include <cmath>
#include <limits>
#include <numbers>
#include <span>
#include <vector>

namespace {

  template <typename T> using V3   = LK::Vec3<T>;
  template <typename T> using Poly = fx::Poly<T>;
  template <typename T> V3<T> v3( T a, T b, T c ) { return V3<T>{ a, b, c }; }
  using fx::Plane;
  using fx::LD;

  template <typename T>
  struct W { T w, err; };

  template <typename T>
  W<T>
  wr( Poly<T> const & p, unsigned nthreads = 0 ) {
    LK::LinkingNumber<T> l(1);
    fx::load( l, 0, p );
    W<T> r{ T(99), T(99) };
    r.w = l.writhe( 0, r.err );
    // the multi threaded version must agree within the certified errors
    if ( nthreads != 0 ) {
      l.set_num_threads( nthreads );
      W<T> m{ T(99), T(99) };
      m.w = l.writhe_mt( 0, m.err );
      CHECK_NEAR( m.w, r.w, LD(m.err) + LD(r.err) );
      CHECK( m.err >= 0 );
    }
    CHECK( r.err >= 0 );
    CHECK( std::isfinite(r.w) );
    return r;
  }

  template <typename T>
  Poly<T> trefoil( int n = 200 ) { return fx::torus_curve<T>( 2, 3, 0, n ); }

  // agree within the certified errors (sum of the errors of the operands)
  template <typename T>
  bool near( W<T> const & a, LD b, LD berr = 0 ) { return std::fabs( LD(a.w) - b ) <= LD(a.err) + berr; }

}

TEST_CASE_FP( planar_curves_have_null_writhe ) {
  for ( int n : { 3, 4, 5, 8, 20, 57 } ) {
    auto const r = wr( fx::ring<T>( 0, 0, 0, 1, Plane::XY, n ), 3 );
    CHECK_NEAR( r.w, 0, r.err );
    CHECK( r.err < T(0.5) );
    CHECK_NEAR( wr( fx::ring<T>( 2, -1, 4, LD(0.3), Plane::XZ, n ) ).w, 0, 1e-3 );
    CHECK_NEAR( wr( fx::ring<T>( 2, -1, 4, LD(0.3), Plane::YZ, n ) ).w, 0, 1e-3 );
  }
  // irregular planar polygon (star shaped, deterministic perturbation) in a tilted plane
  lktest::Lcg rng(3);
  Poly<T> star;
  int const n = 41;
  for ( int i = 0; i < n; ++i ) {
    LD const t = 2*fx::pi*i/n, r = 1 + LD(rng.uniform(-0.4,0.4));
    star.push_back( { T(r*std::cos(t)), T(r*std::sin(t)), T(0) } );
  }
  auto const s0 = wr( star, 4 );
  CHECK_NEAR( s0.w, 0, s0.err );
  auto const s1 = wr( fx::rotated( fx::translated( star, 3, 4, 5 ), LD(0.9) ), 2 );
  CHECK_NEAR( s1.w, 0, s1.err + LD(1e-3) );
}

TEST_CASE_FP( trefoil_writhe_symmetries ) {
  auto const K  = trefoil<T>();
  auto const w0 = wr( K, 3 );
  // chirality: clearly nonzero, with the sign convention of the linking number
  // (the parallel curve of the same torus curve has lk = -p q < 0)
  CHECK( w0.w < -2 );
  CHECK( w0.w > -4 );
  // independent quadrature of the Gauss integral
  CHECK_NEAR( w0.w, fx::gauss_writhe( K ), 0.15 );
  // mirror image: Wr -> -Wr
  auto const wm = wr( fx::mirrored_z( K ) );
  CHECK_NEAR( wm.w, -w0.w, LD(w0.err) + LD(wm.err) );
  // orientation reversal: unchanged
  auto const wrv = wr( fx::reversed( K ) );
  CHECK_NEAR( wrv.w, w0.w, LD(w0.err) + LD(wrv.err) );
  // the opposite trefoil T(2,-3)
  auto const wn = wr( fx::torus_curve<T>( 2, -3, 0, 200 ) );
  CHECK_NEAR( wn.w, -w0.w, LD(w0.err) + LD(wn.err) + 1e-3L );
  // relabelling of the starting vertex, translation, rotation, scaling
  for ( auto const & P : { fx::shifted( K, 37 ), fx::translated( K, 500, -300, 20 ), fx::rotated( K, LD(1.3) ),
                           fx::scaled( K, LD(1e-3) ), fx::scaled( K, LD(1e3) ) } ) {
    auto const w = wr( P );
    CHECK_NEAR( w.w, w0.w, LD(w0.err) + LD(w.err) + ( std::is_same_v<T,float> ? 1e-2L : 1e-6L ) );
  }
}

TEST_CASE_FP( writhe_weights_and_empty_curve ) {
  auto const K = trefoil<T>( 120 );
  LK::LinkingNumber<T> l(2);
  fx::load( l, 0, K );
  T e1;
  T const w1 = l.writhe( 0, e1 );
  // weight w on every edge: bilinear -> w^2 Wr
  for ( int w : { 2, -1, -2, 3 } ) {
    l.reset( 0 );
    for ( std::size_t i = 0; i < K.size(); ++i ) {
      V3<T> const & a = K[i], & b = K[(i+1)%K.size()];
      l.add_segment( 0, a[0], a[1], a[2], b[0], b[1], b[2], w );
    }
    T e2;
    T const w2 = l.writhe( 0, e2 );
    CHECK_NEAR( w2, LD(w*w)*w1, LD(e2) + LD(w*w)*LD(e1) );
    CHECK( e2 >= 0 );
    l.set_num_threads( 3 );
    T e3;
    T const w3 = l.writhe_mt( 0, e3 );
    CHECK_NEAR( w3, w2, LD(e2) + LD(e3) );
  }
  // weight zero edges are ignored: a crossing zero weight edge changes nothing
  fx::load( l, 0, K );
  T const wbase = l.writhe( 0, e1 );
  l.add_segment( 0, 0,0,0, 3,0,0, 0 );
  l.add_segment( 0, K[0][0],K[0][1],K[0][2], K[10][0],K[10][1],K[10][2], 0 );
  T e4;
  CHECK_EQ( l.writhe( 0, e4 ), wbase );
  CHECK_EQ( e4, e1 );
  // an empty curve: Wr = 0 and error = 0, not counted as a computation
  T e = 123;
  CHECK_EQ( l.writhe( 1, e ), T(0) );
  CHECK_EQ( e, T(0) );
  e = 123;
  CHECK_EQ( l.writhe_mt( 1, e ), T(0) );
  CHECK_EQ( e, T(0) );
  // single point / two points
  l.init_curve( 1, 1, 2, 3 );
  l.close_curve( 1 );
  CHECK_NEAR( l.writhe( 1, e ), 0, e );
  l.reset( 1 );
  l.add_curve( 1, std::vector<V3<T>>{ v3<T>(0,0,0), v3<T>(1,2,3) } );
  CHECK_NEAR( l.writhe( 1, e ), 0, e );
}

TEST_CASE_FP( writhe_mt_matches_single_thread ) {
  auto const K = trefoil<T>( 160 );
  LK::LinkingNumber<T> l(1);
  fx::load( l, 0, K );
  T e1;
  T const w1 = l.writhe( 0, e1 );
  // one worker: same arithmetic, same bits
  l.set_num_threads( 1 );
  T e2;
  T const w2 = l.writhe_mt( 0, e2 );
  CHECK( w1 == w2 );
  CHECK( e1 == e2 );
  // any number of workers: the same value within the certified errors, the same
  // for repeated calls (static partition: deterministic)
  for ( unsigned nt : { 2u, 3u, 4u, 7u, 16u, 200u, 0u } ) {
    l.set_num_threads( nt );
    T e3, e4;
    T const w3 = l.writhe_mt( 0, e3 );
    T const w4 = l.writhe_mt( 0, e4 );
    CHECK_NEAR( w3, w1, LD(e1) + LD(e3) );
    CHECK( w3 == w4 );
    CHECK( e3 == e4 );
    CHECK( e3 > 0 );
  }
}

TEST_CASE_FP( writhe_of_two_pieces_is_sum_plus_twice_the_linking_number ) {
  struct Case { Poly<T> a, b; int lk; };
  std::vector<Case> cases;
  cases.push_back( { fx::ring<T>( 0, 0, 0, 1, Plane::XY, 48 ), fx::ring<T>( 1, 0, 0, 1, Plane::XZ, 48 ), -1 } );
  cases.push_back( { fx::ring<T>( 0, 0, 0, 1, Plane::XY, 48 ), fx::ring<T>( 5, 0, 0, 1, Plane::XZ, 48 ), 0 } );
  cases.push_back( { fx::torus_curve<T>( 1, 2, 0, 100 ), fx::torus_curve<T>( 1, 2, fx::pi, 100 ), -2 } );
  cases.push_back( { trefoil<T>( 100 ), fx::torus_curve<T>( 2, 3, fx::pi/2, 100 ), -6 } );
  for ( auto const & c : cases ) {
    LK::LinkingNumber<T> l(3);
    fx::load( l, 0, c.a );
    fx::load( l, 1, c.b );
    CHECK_EQ( l.eval( 0, 1 ), c.lk );
    // both pieces in one curve with a weight 0 edge in between
    l.reset( 2 );
    for ( auto const * p : { &c.a, &c.b } ) {
      for ( std::size_t i = 0; i < p->size(); ++i ) {
        V3<T> const & u = (*p)[i], & v = (*p)[(i+1)%p->size()];
        l.add_segment( 2, u[0], u[1], u[2], v[0], v[1], v[2], 1 );
      }
    }
    T ea, eb, eab, eabm;
    T const wa  = l.writhe( 0, ea );
    T const wb  = l.writhe( 1, eb );
    T const wab = l.writhe( 2, eab );
    CHECK_NEAR( wab, LD(wa)+LD(wb)+2*c.lk, LD(ea)+LD(eb)+LD(eab) );
    l.set_num_threads( 5 );
    T const wabm = l.writhe_mt( 2, eabm );
    CHECK_NEAR( wabm, wab, LD(eab)+LD(eabm) );

    // Segment storage order does not define geometric adjacency. Reorder the
    // components and repeat without a zero-weight separator.
    l.reset( 2 );
    for ( auto const * p : { &c.b, &c.a } )
      for ( std::size_t i = 0; i < p->size(); ++i ) {
        V3<T> const & u = (*p)[i], & v = (*p)[(i+1)%p->size()];
        l.add_segment( 2, u[0], u[1], u[2], v[0], v[1], v[2], 1 );
      }
    T er;
    T const wr = l.writhe( 2, er );
    CHECK_NEAR( wr, LD(wa)+LD(wb)+2*c.lk, LD(ea)+LD(eb)+LD(er) );
    l.set_num_threads( 5 );
    T erm;
    T const wrm = l.writhe_mt( 2, erm );
    CHECK_NEAR( wrm, LD(wa)+LD(wb)+2*c.lk, LD(ea)+LD(eb)+LD(erm) );
  }
}

TEST_CASE_FP( interleaved_weighted_hopf_components ) {
  // Both components are planar. With weights -3 and 5 the only contribution
  // is 2*(-3)*5*Lk(A,B) = 30. No two consecutive stored edges are incident.
  auto const a = fx::ring<T>( 0, 0, 0, 1, Plane::XY, 16 );
  auto const b = fx::ring<T>( 1, 0, 0, 1, Plane::XZ, 16 );
  LK::LinkingNumber<T> l(1);
  for ( std::size_t i = 0; i < a.size(); ++i ) {
    for ( auto const * p : { &a, &b } ) {
      auto const & x = (*p)[i];
      auto const & y = (*p)[(i+1)%p->size()];
      l.add_segment( 0, x[0],x[1],x[2], y[0],y[1],y[2], p == &a ? -3 : 5 );
    }
  }
  T e;
  T const w = l.writhe( 0, e );
  CHECK_NEAR( w, 30, e );
  CHECK( e >= 16*LK::Constants<T>::u_round*16 && e < T(0.1) );
  l.set_num_threads(3);
  T const wm = l.writhe_mt( 0, e );
  CHECK_NEAR( wm, 30, e );
}

TEST_CASE_FP( writhe_error_paths ) {
  LK::LinkingNumber<T> l(2);
  fx::load( l, 0, trefoil<T>( 60 ) );
  T e = 7;
  CHECK_THROWS_WITH( (void) l.writhe( 2, e ), "writhe" );
  CHECK_THROWS( (void) l.writhe( 0xFFFFFFFFu, e ) );
  CHECK_THROWS_WITH( (void) l.writhe_mt( 2, e ), "writhe_mt" );
  l.set_num_threads( 4 );
  CHECK_THROWS( (void) l.writhe_mt( 9, e ) );
  // self crossing polygon (planar bow tie): the writhe is not certifiable
  l.add_curve( 1, std::vector<V3<T>>{ v3<T>(0,0,0), v3<T>(2,2,0), v3<T>(2,0,0), v3<T>(0,2,0) } );   // bow tie: edges cross at (1,1,0)
  CHECK_THROWS( (void) l.writhe( 1, e ) );
  CHECK_THROWS( (void) l.writhe_mt( 1, e ) );
  // non finite coordinates
  Poly<T> K = trefoil<T>( 60 );
  K[7][1] = std::numeric_limits<T>::quiet_NaN();
  fx::load( l, 1, K );
  CHECK_THROWS( (void) l.writhe( 1, e ) );
  CHECK_THROWS( (void) l.writhe_mt( 1, e ) );
  // usable afterwards
  fx::load( l, 1, trefoil<T>( 60 ) );
  CHECK_NOTHROW( (void) l.writhe( 1, e ) );
}

LKT_MAIN( "test_writhe" )

TEST_CASE_FP( writhe_cusp_at_the_closing_vertex ) {
  // The last and the first edge of a closed curve are neighbours: they share the
  // closing vertex and must be skipped like any other pair of adjacent edges
  // (their contribution is zero).  Here the curve has a sharp spike at v0, so
  // that the last edge enters v0 and the first one almost backtracks:
  // Angle::build on that pair is ambiguous (x2 below the threshold) and throws.
  T const h = std::sqrt( std::numeric_limits<T>::epsilon() );
  std::vector<V3<T>> const A = {
    v3<T>( 0, 0, 0 ), v3<T>( 1, h, 0 ), v3<T>( 1, 1, 1 ), v3<T>( 2, 1, 1 ), v3<T>( 2, 0, 0 )
  };
  // the same closed curve, cyclically relabelled so that the spike is an interior vertex
  std::vector<V3<T>> B( A.begin()+1, A.end() );
  B.push_back( A[0] );
  // the pair (last,first) is the only ambiguous one
  {
    LK::Angle<T> a;
    CHECK_THROWS( a.build( A[0], A[1], A[4], A[0] ) );
  }
  LK::LinkingNumber<T> l(2);
  l.add_curve( 0, std::span<V3<T> const>( A ) );
  l.add_curve( 1, std::span<V3<T> const>( B ) );
  T ea = -1, eb = -1;
  T wa = 0, wb = 0;
  CHECK_NOTHROW( wa = l.writhe( 0, ea ) );
  CHECK_NOTHROW( wb = l.writhe( 1, eb ) );
  CHECK( std::isfinite(wa) && std::isfinite(wb) && ea >= 0 && eb >= 0 );
  CHECK_NEAR( wa, wb, LD(ea) + LD(eb) );
  l.set_num_threads( 3 );
  T em = -1, wm = 0;
  CHECK_NOTHROW( wm = l.writhe_mt( 0, em ) );
  CHECK_NEAR( wm, wa, LD(ea) + LD(em) );
}
