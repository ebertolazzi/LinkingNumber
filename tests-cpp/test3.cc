// API, concepts, error handling and multi-threading of LK::LinkingNumber.
#include "linking_number.hh"
#include "check.hh"

#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <numbers>
#include <vector>

namespace {

  struct MyPoint { double x, y, z; };          // aggregate with x,y,z
  struct MyFloatPoint { float x, y, z; };      // converts to double

  // matrix-like object with operator()(i,j)
  struct Matrix {
    unsigned ld;
    std::vector<int> data;
    Matrix( unsigned r, unsigned c ) : ld(r), data(std::size_t(r)*c) {}
    int & operator () ( unsigned i, unsigned j ) { return data[i+std::size_t(j)*ld]; }
  };

  static_assert( LK::PointLike<MyPoint,double> );
  static_assert( LK::PointLike<MyFloatPoint,double> );
  static_assert( !LK::PointLike<std::array<double,3>,double> );
  static_assert( LK::PointRange<std::vector<MyPoint>,double> );
  static_assert( !LK::PointRange<std::vector<int>,double> );

  // I_max = floor(pi/(2u)) = floor(pi*2^52), tau_x = 50.03u (paper constants)
  static_assert( LK::Constants<double>::I_max == 14148475504056880ULL );
  static_assert( LK::Constants<double>::tau_x >= 50.03*(std::numeric_limits<double>::epsilon()/2) );
  static_assert( LK::Constants<long double>::I_max > 0 );
  static_assert( !std::is_copy_constructible_v<LK::LinkingNumber<double>> );
  static_assert( !std::is_copy_assignable_v<LK::LinkingNumber<double>> );

  // closed polygon approximating a circle
  template <typename P>
  std::vector<P>
  ring( double cx, double cy, double cz, double r, bool plane_xy, int n ) {
    std::vector<P> v;
    for ( int i = 0; i < n; ++i ) {
      double t = 2*std::numbers::pi*i/n;
      using R = decltype(P::x);
      if ( plane_xy ) v.push_back( P{ R(cx + r*std::cos(t)), R(cy + r*std::sin(t)), R(cz) } );
      else            v.push_back( P{ R(cx + r*std::cos(t)), R(cy), R(cz + r*std::sin(t)) } );
    }
    return v;
  }

  template <typename T>
  void
  hopf() {
    LK::LinkingNumber<T> lk(2);
    // unit circle in xy plane, unit circle in xz plane centred at (1,0,0): Hopf link
    auto a = ring<typename LK::LinkingNumber<T>::pnt3>( 0, 0, 0, 1, true,  64 );
    auto b = ring<typename LK::LinkingNumber<T>::pnt3>( 1, 0, 0, 1, false, 64 );
    int l = lk.eval( a, b );
    CHECK( l == 1 || l == -1 );
    CHECK( lk.eval(1,0) == l );
    // far apart: unlinked
    auto c = ring<typename LK::LinkingNumber<T>::pnt3>( 5, 0, 0, 1, false, 64 );
    CHECK( lk.eval( a, c ) == 0 );
  }

}

int
main() {

  using LKd = LK::LinkingNumber<double>;

  // ---- Hopf link in the three precisions ----------------------------------
  hopf<float>();
  hopf<double>();
  hopf<long double>();

  LKd lk(4);

  // ---- all the add_curve flavours give the same curve -----------------------
  auto ringA = ring<MyPoint>( 0, 0, 0, 1, true,  50 );
  auto ringB = ring<MyPoint>( 1, 0, 0, 1, false, 50 );
  int const L = lk.eval( ringA, ringB );
  CHECK( L == 1 || L == -1 );

  std::vector<LK::Vec3<double>> arrA, arrB;
  for ( auto const & p : ringA ) arrA.push_back( { p.x, p.y, p.z } );
  for ( auto const & p : ringB ) arrB.push_back( { p.x, p.y, p.z } );
  CHECK( lk.eval( arrA, arrB ) == L );                              // span<Vec3>
  std::vector<std::array<double,3>> raw( arrA.begin(), arrA.end() );
  std::vector<std::array<double,3>> raw2( arrB.begin(), arrB.end() );
  CHECK( lk.eval( std::span<LK::Vec3<double> const>(raw), std::span<LK::Vec3<double> const>(raw2) ) == L );
  double pa[50][3], pb[50][3]; // C-style n x 3 arrays
  for ( std::size_t i = 0; i < 50; ++i ) {
    pa[i][0] = ringA[i].x; pa[i][1] = ringA[i].y; pa[i][2] = ringA[i].z;
    pb[i][0] = ringB[i].x; pb[i][1] = ringB[i].y; pb[i][2] = ringB[i].z;
  }
  CHECK( lk.eval( pa, 50, pb, 50 ) == L );
  // filtered range (ranges adaptors)
  auto view = ringA | std::views::filter( []( MyPoint const & ) { return true; } );
  lk.add_curve( 0, view );
  lk.add_curve( 1, ringB );
  CHECK( lk.eval(0,1) == L );

  // ---- multi-threaded evaluation -------------------------------------------
  for ( unsigned nt : { 1u, 2u, 3u, 7u, 0u } ) {
    lk.set_num_threads( nt );
    CHECK( lk.num_threads() >= 1 );
    CHECK( lk.eval_mt(0,1) == L );
  }

  // ---- evals: matrix of linking numbers, multi-threaded --------------------
  lk.add_curve( 2, ring<MyPoint>( 8, 0, 0, 1, false, 50 ) );       // far away
  lk.add_curve( 3, ring<MyPoint>( -1.2, 0, 0, 0.5, false, 50 ) );  // linked with curve 0 only
  unsigned const ic[] = { 0, 1 };
  unsigned const jc[] = { 2, 3 };
  int mat[4] = { 99, 99, 99, 99 };
  lk.evals( ic, 2, jc, 2, mat );                // mat[i+j*2]
  CHECK( mat[0+0*2] == 0 );
  CHECK( mat[1+0*2] == 0 );
  CHECK( mat[0+1*2] == lk.eval(0,3) && std::abs(mat[0+1*2]) == 1 );
  CHECK( mat[1+1*2] == 0 );
  Matrix M(2,2);
  lk.evals( ic, 2, jc, 2, M );
  CHECK( M(0,0) == 0 && M(1,0) == 0 && M(0,1) == mat[0+1*2] && M(1,1) == 0 );
  CHECK( lk.lk_computed() > 0 );

  // ---- writhe and writhe_mt --------------------------------------------------
  {
    LKd w(1);
    // a planar convex polygon has null writhe
    w.add_curve( 0, ring<MyPoint>( 0, 0, 0, 1, true, 20 ) );
    double e1 = -1, e2 = -1;
    double const w1 = w.writhe( 0, e1 );
    for ( unsigned nt : { 1u, 4u } ) {
      w.set_num_threads( nt );
      double const w2 = w.writhe_mt( 0, e2 );
      CHECK( std::abs(w1-w2) <= e1 + e2 );
      CHECK( e2 >= 0 );
    }
    CHECK( std::abs(w1) <= e1 );
  }

  // ---- empty curves ------------------------------------------------------------
  {
    LKd e(2);
    int l = 123; double f = 123;
    e.evaluate( 0, 1, l, f );
    CHECK( l == 0 && f == 0 );          // fraction is initialised
    CHECK( e.eval(0,1) == 0 );
    CHECK( e.eval_mt(0,1) == 0 );
    double err = 123;
    CHECK( e.writhe(0,err) == 0 && err == 0 );
    err = 123;
    CHECK( e.writhe_mt(0,err) == 0 && err == 0 );
    CHECK_THROWS( e.close_curve(0) );   // closing an empty curve
    e.add_curve( 0, std::vector<MyPoint>{} );
    CHECK( e.eval(0,1) == 0 );
    e.add_curve( 0, static_cast<double const (*)[3]>(nullptr), 0 );
  }

  // ---- argument errors -----------------------------------------------------------
  {
    LKd e(2);
    CHECK_THROWS( e.reset(2) );
    CHECK_THROWS( e.init_curve(5,0,0,0) );
    CHECK_THROWS( e.add_point(2,0,0,0) );
    CHECK_THROWS( e.add_segment(2,0,0,0,1,1,1,1) );
    CHECK_THROWS( e.eval(0,2) );
    CHECK_THROWS( e.eval_mt(2,0) );
    double dummy = 0;
    CHECK_THROWS( e.writhe(7,dummy) );
    // intersecting curves are detected, also from worker threads
    // the edge (1,0,-1)-(1,0,1) of curve 1 crosses the edge (0,0,0)-(2,0,0) of curve 0
    e.add_curve( 0, std::vector<MyPoint>{ {0,0,0}, {2,0,0}, {2,2,0}, {0,2,0} } );
    e.add_curve( 1, std::vector<MyPoint>{ {1,0,-1}, {1,0,1}, {1.5,0,1}, {1.5,0,-1} } );
    CHECK_THROWS( e.eval(0,1) );
    e.set_num_threads( 4 );
    CHECK_THROWS( e.eval_mt(0,1) );
    unsigned const i[] = {0}, j[] = {1};
    int m[1];
    CHECK_THROWS( e.evals( i, 1, j, 1, m ) );
  }

  return lktest::finish("test3");
}
