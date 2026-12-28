// LinkingNumber: construction, setup/reset, init_curve/add_point/close_curve/
// add_segment (incl. weights 0, negative, >1), every add_curve overload, errors.
// The curve content is not observable directly: two constructions describe the
// same segment list iff `evaluate` returns the same integer AND the same
// (bit identical) certified error, which depends on every single segment.
#include "linking_number.hh"
#include "check.hh"
#include "fixtures.hh"

#include <array>
#include <forward_list>
#include <list>
#include <ranges>
#include <span>
#include <thread>
#include <vector>

namespace {

  template <typename T> using V3   = LK::Vec3<T>;
  template <typename T> using Poly = fx::Poly<T>;
  using fx::Plane;

  struct MyPoint  { double x, y, z; };
  template <typename T> struct TPoint { T x, y, z; };      // same precision as the object
  template <typename T> std::vector<TPoint<T>> one_point() { return std::vector<TPoint<T>>( 1, TPoint<T>{0,0,0} ); }
  struct MyFloat  { float  x, y, z; std::string tag = "unused"; };

  template <typename T>
  struct Res { int lk; T frac; };

  template <typename T>
  Res<T>
  run( LK::LinkingNumber<T> const & l, unsigned i = 0, unsigned j = 1 ) {
    Res<T> r{ 99, T(99) };
    l.evaluate( i, j, r.lk, r.frac );
    return r;
  }

  template <typename T>
  Poly<T> A_() { return fx::ring<T>( 0, 0, 0, 1, Plane::XY, 24 ); }
  template <typename T>
  Poly<T> B_() { return fx::ring<T>( 1, 0, 0, 1, Plane::XZ, 24 ); }

  // reference result: both curves loaded with the span overload
  template <typename T>
  Res<T> reference() {
    LK::LinkingNumber<T> l(2);
    fx::load( l, 0, A_<T>() );
    fx::load( l, 1, B_<T>() );
    return run( l );
  }

  template <typename T>
  bool same( Res<T> const & a, Res<T> const & b ) { return a.lk == b.lk && a.frac == b.frac; }

  // build curve `c` by init_curve/add_point/close_curve
  template <typename T>
  void
  by_points( LK::LinkingNumber<T> & l, unsigned c, Poly<T> const & p, int w = 1 ) {
    l.init_curve( c, p[0][0], p[0][1], p[0][2] );
    for ( std::size_t i = 1; i < p.size(); ++i ) l.add_point( c, p[i][0], p[i][1], p[i][2], w );
    l.close_curve( c, w );
  }

  // build curve `c` by add_segment
  template <typename T>
  void
  by_segments( LK::LinkingNumber<T> & l, unsigned c, Poly<T> const & p, int w = 1 ) {
    l.reset( c );
    for ( std::size_t i = 0; i < p.size(); ++i ) {
      V3<T> const & a = p[i], & b = p[(i+1)%p.size()];
      l.add_segment( c, a[0], a[1], a[2], b[0], b[1], b[2], w );
    }
  }

}

// ---------------------------------------------------------------------------------
TEST_CASE_FP( construction_and_setup ) {
  unsigned const hw = std::max( 1u, std::thread::hardware_concurrency() );
  LK::LinkingNumber<T> l(3);
  CHECK_EQ( l.num_threads(), hw );
  CHECK_EQ( l.lk_computed(), 0u );
  // all three curves exist and are empty
  for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 3; ++j ) {
    if ( i == j ) CHECK_THROWS( l.eval(i,j) );   // even when empty
    else          CHECK_EQ( l.eval(i,j), 0 );
  }
  CHECK_THROWS( l.eval(0,3) );
  CHECK_EQ( l.lk_computed(), 0u );               // empty curves are not counted

  l.set_num_threads( 5 );
  CHECK_EQ( l.num_threads(), 5u );
  l.set_num_threads( 1 );
  CHECK_EQ( l.num_threads(), 1u );
  l.set_num_threads( 0 );                        // 0 = automatic
  CHECK_EQ( l.num_threads(), hw );

  // setup: resize, drop every curve, restore automatic thread count
  fx::load( l, 0, A_<T>() );
  fx::load( l, 1, B_<T>() );
  CHECK( l.eval(0,1) != 0 );
  l.set_num_threads( 2 );
  l.setup( 2 );
  CHECK_EQ( l.num_threads(), hw );
  CHECK_EQ( l.eval(0,1), 0 );                    // curves dropped
  CHECK_THROWS( l.eval(0,2) );                   // size is now 2
  l.setup( 4 );
  CHECK_NOTHROW( l.eval(0,3) );
  l.setup( 0 );
  CHECK_THROWS( l.reset(0) );
  CHECK_THROWS( l.eval(0,0) );

  LK::LinkingNumber<T> none(0);
  CHECK_THROWS( none.init_curve(0,0,0,0) );
  CHECK_EQ( none.num_threads(), hw );
}

TEST_CASE_FP( points_segments_and_ranges_describe_the_same_curve ) {
  Res<T> const ref = reference<T>();
  CHECK_EQ( ref.lk, -1 );
  CHECK( ref.frac > 0 && ref.frac < T(0.5) );

  auto const A = A_<T>(), B = B_<T>();
  {
    LK::LinkingNumber<T> l(2);
    by_points( l, 0, A );
    by_points( l, 1, B );
    CHECK( same( run(l), ref ) );
  }
  {
    LK::LinkingNumber<T> l(2);
    by_segments( l, 0, A );
    by_segments( l, 1, B );
    CHECK( same( run(l), ref ) );
  }
  {  // add_point on an empty curve starts the curve (like init_curve)
    LK::LinkingNumber<T> l(2);
    for ( std::size_t i = 0; i < A.size(); ++i ) l.add_point( 0, A[i][0], A[i][1], A[i][2] );
    l.close_curve( 0 );
    by_points( l, 1, B );
    CHECK( same( run(l), ref ) );
  }
  {  // mixing: segments for A, points for B, evaluated in both orders
    LK::LinkingNumber<T> l(2);
    by_segments( l, 0, A );
    by_points  ( l, 1, B );
    CHECK( same( run(l), ref ) );
    CHECK_EQ( run(l,1,0).lk, ref.lk );
  }
  {  // add_curve overloads (all of them must agree bit for bit)
    std::vector<V3<T>> va( A.begin(), A.end() ), vb( B.begin(), B.end() );
    std::list<V3<T>>   la( A.begin(), A.end() );
    LK::LinkingNumber<T> l(2);
    l.add_curve( 0, std::span<V3<T> const>( va ) );
    l.add_curve( 1, std::span<V3<T> const>( vb ) );
    CHECK( same( run(l), ref ) );
    // C array of triples
    std::vector<T> ca( 3*A.size() ), cb( 3*B.size() );
    for ( std::size_t i = 0; i < A.size(); ++i ) for ( std::size_t k = 0; k < 3; ++k ) ca[3*i+k] = A[i][k];
    for ( std::size_t i = 0; i < B.size(); ++i ) for ( std::size_t k = 0; k < 3; ++k ) cb[3*i+k] = B[i][k];
    using Row = T const (*)[3];
    l.add_curve( 0, reinterpret_cast<Row>( ca.data() ), unsigned(A.size()) );
    l.add_curve( 1, reinterpret_cast<Row>( cb.data() ), unsigned(B.size()) );
    CHECK( same( run(l), ref ) );
    // vector<pnt3>, sized range
    using P3 = typename LK::LinkingNumber<T>::pnt3;
    std::vector<P3> pa, pb;
    for ( auto const & p : A ) pa.push_back( { p[0], p[1], p[2] } );
    for ( auto const & p : B ) pb.push_back( { p[0], p[1], p[2] } );
    l.add_curve( 0, pa );
    l.add_curve( 1, pb );
    CHECK( same( run(l), ref ) );
    // std::list (sized, bidirectional)
    std::list<P3> lpa( pa.begin(), pa.end() );
    l.add_curve( 0, lpa );
    CHECK( same( run(l), ref ) );
    // std::forward_list: input range without size()
    std::forward_list<P3> fpa( pa.begin(), pa.end() );
    l.add_curve( 0, fpa );
    CHECK( same( run(l), ref ) );
    // views: filter (not sized, not const iterable), rvalue transform
    l.add_curve( 0, pa | std::views::filter( []( P3 const & ) { return true; } ) );
    CHECK( same( run(l), ref ) );
    l.add_curve( 1, std::views::iota( std::size_t(0), pb.size() )
                    | std::views::transform( [&]( std::size_t i ) { return pb[i]; } ) );
    CHECK( same( run(l), ref ) );
    // std::span of points
    l.add_curve( 0, std::span<P3 const>( pa ) );
    CHECK( same( run(l), ref ) );
    // heterogeneous user types: double / float members converted to T
    if constexpr ( std::is_same_v<T,double> ) {
      std::vector<MyPoint> m;
      for ( auto const & p : A ) m.push_back( { p[0], p[1], p[2] } );
      l.add_curve( 0, m );
      CHECK( same( run(l), ref ) );
    }
    if constexpr ( std::is_same_v<T,float> ) {
      std::vector<MyFloat> m;
      for ( auto const & p : A ) m.push_back( { p[0], p[1], p[2], "" } );
      l.add_curve( 0, m );
      CHECK( same( run(l), ref ) );
    }
  }
  {  // C array overload used with a true 2D array
    T a[3][3] = { {0,0,0}, {1,0,0}, {0,1,0} };
    LK::LinkingNumber<T> l(2);
    CHECK_NOTHROW( l.add_curve( 0, a, 3 ) );
  }
}

TEST_CASE_FP( add_curve_replaces_and_reset_clears ) {
  Res<T> const ref = reference<T>();
  LK::LinkingNumber<T> l(2);
  fx::load( l, 0, A_<T>() );
  fx::load( l, 1, B_<T>() );
  // loading again must replace, not append
  fx::load( l, 0, A_<T>() );
  fx::load( l, 1, B_<T>() );
  CHECK( same( run(l), ref ) );
  // init_curve restarts a populated curve
  by_points( l, 0, A_<T>() );
  l.init_curve( 0, 5, 5, 5 );                    // single point: degenerate curve
  l.init_curve( 0, 0, 0, 0 );
  by_points( l, 0, A_<T>() );                    // init_curve inside by_points restarts again
  CHECK( same( run(l), ref ) );
  // reset empties the curve, keeps the others and the number of curves
  l.reset( 0 );
  CHECK_EQ( l.eval(0,1), 0 );
  Res<T> const r = run(l);
  CHECK( r.lk == 0 && r.frac == 0 );
  fx::load( l, 0, A_<T>() );
  CHECK( same( run(l), ref ) );                  // curve 1 survived the reset of 0
  l.reset( 1, 1000 );                            // with reserve
  CHECK_EQ( l.eval(0,1), 0 );
  // the object is reusable after emptying
  fx::load( l, 1, B_<T>() );
  CHECK( same( run(l), ref ) );
  // reset of an already empty curve is fine
  l.reset( 0 ); l.reset( 0 ); l.reset( 0, 3 );
  CHECK_EQ( l.eval(0,1), 0 );
}

TEST_CASE_FP( degenerate_curves ) {
  LK::LinkingNumber<T> l(3);
  fx::load( l, 1, B_<T>() );
  // empty curve (add_curve with empty input of every flavour)
  l.add_curve( 0, std::span<V3<T> const>() );
  CHECK_EQ( l.eval(0,1), 0 );
  l.add_curve( 0, std::vector<TPoint<T>>() );
  CHECK_EQ( l.eval(0,1), 0 );
  l.add_curve( 0, static_cast<T const (*)[3]>(nullptr), 0 );
  CHECK_EQ( l.eval(0,1), 0 );
  l.add_curve( 0, std::views::iota(0,0) | std::views::transform( []( int ) { return TPoint<T>{0,0,0}; } ) );
  CHECK_EQ( l.eval(0,1), 0 );
  CHECK_THROWS_WITH( l.close_curve(0), "empty" );
  // single point: a zero length closed polygon links with nothing
  l.init_curve( 0, T(0.2), T(0.1), T(0.3) );
  l.close_curve( 0 );
  CHECK_EQ( l.eval(0,1), 0 );
  // two points: an arc run forth and back is null homologous
  std::array<V3<T>,2> two = { V3<T>{ T(0.2), T(0.1), T(0.3) }, V3<T>{ T(0.2), T(0.1), T(3) } };
  l.add_curve( 0, std::span<V3<T> const>( two ) );
  CHECK_EQ( l.eval(0,1), 0 );
  CHECK_EQ( l.eval(1,0), 0 );
  // an arc threaded through the other circle, forth and back, is still null
  std::array<V3<T>,2> thread_ = { V3<T>{ T(0.1), T(0.2), T(-1) }, V3<T>{ T(0.1), T(0.2), T(1) } };
  l.add_curve( 2, std::span<V3<T> const>( thread_ ) );
  fx::load( l, 0, A_<T>() );
  CHECK_EQ( l.eval(2,0), 0 );
  CHECK_EQ( l.eval(2,1), 0 );
}

TEST_CASE_FP( weights ) {
  Res<T> const ref = reference<T>();
  auto const A = A_<T>(), B = B_<T>();
  for ( int w : { 2, 3, -1, -2 } ) {
    // all edges of A with weight w:  L -> w L   (both construction styles)
    LK::LinkingNumber<T> l(2);
    by_points( l, 0, A, w );
    by_points( l, 1, B );
    CHECK_EQ( l.eval(0,1), w*ref.lk );
    CHECK_EQ( l.eval(1,0), w*ref.lk );          // symmetric also when the weighted curve is the "column"
    by_segments( l, 0, A, w );
    CHECK_EQ( l.eval(0,1), w*ref.lk );
    CHECK_EQ( l.eval_mt(0,1), w*ref.lk );
    // weight on B only
    by_points( l, 0, A );
    by_points( l, 1, B, w );
    CHECK_EQ( l.eval(0,1), w*ref.lk );
    // weights on both: product
    by_points( l, 0, A, w );
    CHECK_EQ( l.eval(0,1), w*w*ref.lk );
  }
  {  // weight 1 explicit == default
    LK::LinkingNumber<T> l(2);
    by_points( l, 0, A, 1 );
    by_points( l, 1, B, 1 );
    CHECK( same( run(l), ref ) );
  }
  {  // all weights zero: nothing contributes
    LK::LinkingNumber<T> l(2);
    by_segments( l, 0, A, 0 );
    by_points  ( l, 1, B );
    Res<T> r = run(l);
    CHECK( r.lk == 0 );
    CHECK_EQ( l.eval(0,1), 0 );
    CHECK_EQ( l.eval_mt(0,1), 0 );
    by_segments( l, 0, A );
    by_segments( l, 1, B, 0 );
    CHECK_EQ( l.eval(0,1), 0 );
  }
  {  // a weight 0 segment is skipped altogether: it can cross the other curve
     // without making the evaluation fail and without changing a single bit
    LK::LinkingNumber<T> l(2);
    by_points( l, 0, A );
    by_points( l, 1, B );
    // A crosses the plane of B at (1,0,0) (inside B), B crosses the xy plane at (0,0,0) and (2,0,0)
    l.add_segment( 0, 0,0,0, 2,0,0, 0 );          // lies on B's points (0,0,0),(2,0,0)
    l.add_segment( 1, 1,0,-5, 1,0,5, 0 );         // passes through A's vertex region
    l.add_segment( 1, 1,0,0, 1,0,1, 0 );          // touches A
    CHECK( same( run(l), ref ) );
    CHECK_EQ( l.eval_mt(0,1), ref.lk );
    // the same segment with weight 1 breaks the certification
    l.add_segment( 0, 0,0,0, 2,0,0, 1 );
    CHECK_THROWS( l.eval(0,1) );
  }
  {  // multiplicity: an edge listed twice == the edge with weight 2 (different summation trees)
    auto A2 = A;
    LK::LinkingNumber<T> l(2), m(2);
    by_points( l, 1, B );
    by_points( m, 1, B );
    // l: every edge doubled; m: every edge with weight 2
    l.reset( 0 );
    for ( std::size_t i = 0; i < A.size(); ++i ) {
      V3<T> const & a = A[i], & b = A[(i+1)%A.size()];
      l.add_segment( 0, a[0], a[1], a[2], b[0], b[1], b[2], 1 );
      l.add_segment( 0, a[0], a[1], a[2], b[0], b[1], b[2], 1 );
    }
    by_segments( m, 0, A, 2 );
    CHECK_EQ( run(l).lk, run(m).lk );
    CHECK_EQ( l.eval(0,1), 2*ref.lk );
    // and weight -1 is the reversed orientation (same lk up to the sign)
    by_segments( l, 0, A, -1 );
    by_segments( m, 0, fx::reversed(A), 1 );
    CHECK_EQ( l.eval(0,1), -ref.lk );
    CHECK_EQ( m.eval(0,1), -ref.lk );
  }
}

TEST_CASE_FP( closing_and_open_ended_construction ) {
  // close_curve joins the last point to the first and can be called repeatedly
  Res<T> const ref = reference<T>();
  LK::LinkingNumber<T> l(2);
  by_points( l, 0, A_<T>() );
  by_points( l, 1, B_<T>() );
  l.close_curve( 0 );
  l.close_curve( 0, 1 );
  CHECK( same( run(l), ref ) );
  // refining the polygon (midpoints) does not change the integer
  fx::load( l, 0, fx::refined( A_<T>() ) );
  CHECK_EQ( l.eval(0,1), ref.lk );
  // cyclic relabelling of the vertices does not change the integer
  fx::load( l, 0, fx::shifted( A_<T>(), 7 ) );
  fx::load( l, 1, fx::shifted( B_<T>(), 13 ) );
  CHECK_EQ( l.eval(0,1), ref.lk );
  // ... also reversing the vertex order flips the sign
  fx::load( l, 1, fx::reversed( B_<T>() ) );
  CHECK_EQ( l.eval(0,1), -ref.lk );
}

TEST_CASE_FP( index_errors_of_the_builders ) {
  LK::LinkingNumber<T> l(2);
  CHECK_THROWS_WITH( l.reset(2),                         "out of range" );
  CHECK_THROWS_WITH( l.reset(2,10),                      "reset" );
  CHECK_THROWS_WITH( l.init_curve(2,0,0,0),              "init_curve" );
  CHECK_THROWS_WITH( l.add_point(7,0,0,0),               "add_point" );
  CHECK_THROWS_WITH( l.add_point(2,0,0,0,3),             "index 2" );
  CHECK_THROWS_WITH( l.close_curve(2),                   "close_curve" );
  CHECK_THROWS_WITH( l.add_segment(2,0,0,0,1,1,1,1),     "add_segment" );
  CHECK_THROWS( l.add_curve( 2, std::span<V3<T> const>() ) );
  CHECK_THROWS( l.add_curve( 2, one_point<T>() ) );
  T c[1][3] = { {0,0,0} };
  CHECK_THROWS( l.add_curve( 2, c, 1 ) );
  CHECK_THROWS( l.add_curve( 0xFFFFFFFFu, c, 1 ) );
  // an invalid index does not corrupt the object
  Res<T> const ref = reference<T>();
  fx::load( l, 0, A_<T>() );
  fx::load( l, 1, B_<T>() );
  CHECK( same( run(l), ref ) );
}

LKT_MAIN( "test_curves" )
