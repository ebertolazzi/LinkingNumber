// LinkingNumber::evaluate / eval (all overloads) / eval_mt / evals / lk_computed
// against analytic links: Hopf link, torus links T(2,2k), (p,q) torus curves vs
// the core circle (linking number q) and a meridian circle (linking number p),
// weights, invariances, thread independence and error paths.
//
// Sign convention (cross-checked in every case with an independent Gauss
// integral quadrature): the Hopf link `ring in XY` + `ring in XZ centred at
// (1,0,0)` has lk = -1; two parallel (p,q) torus curves have lk = -p*q, the
// core circle links the (p,q) curve with -q, a meridian circle with -p.
#include "linking_number.hh"
#include "check.hh"
#include "fixtures.hh"

#include <array>
#include <cmath>
#include <list>
#include <numbers>
#include <ranges>
#include <span>
#include <thread>
#include <vector>

namespace {

  template <typename T> using V3   = LK::Vec3<T>;
  template <typename T> using Poly = fx::Poly<T>;
  using fx::Plane;
  using fx::LD;

  template <typename T> Poly<T> hopfA( int n = 48 ) { return fx::ring<T>( 0, 0, 0, 1, Plane::XY, n ); }
  template <typename T> Poly<T> hopfB( int n = 48 ) { return fx::ring<T>( 1, 0, 0, 1, Plane::XZ, n ); }

  template <typename T> struct TPoint { T x, y, z; };
  // function call syntax: commas of a braced list would split macro arguments
  template <typename T> V3<T> v3( T a, T b, T c ) { return V3<T>{ a, b, c }; }
  template <typename T> Poly<T> poly4( V3<T> a, V3<T> b, V3<T> c, V3<T> d ) { return Poly<T>{ a, b, c, d }; }

  template <typename T>
  int
  lk_of( Poly<T> const & a, Poly<T> const & b ) {
    LK::LinkingNumber<T> l(2);
    fx::load( l, 0, a );
    fx::load( l, 1, b );
    int const r = l.eval( 0, 1 );
    l.set_num_threads( 3 );
    CHECK_EQ( l.eval_mt( 0, 1 ), r );            // every case also checks the mt version
    CHECK_EQ( l.eval( 1, 0 ), r );               // and the symmetry L(a,b) = L(b,a)
    return r;
  }

  // identify the integer with the Gauss integral quadrature as well
  template <typename T>
  void
  expect_lk( Poly<T> const & a, Poly<T> const & b, int expected ) {
    CHECK_EQ( lk_of( a, b ), expected );
    CHECK_NEAR( fx::gauss_polys( a, b ), expected, 0.15 );   // midpoint rule: identifies the integer
  }

  // the (p,q) torus curve, the core circle and a meridian circle
  template <typename T> Poly<T> tcurve( int p, int q, LD ph = 0 ) { return fx::torus_curve<T>( p, q, ph, fx::torus_n(p,q) ); }
  template <typename T> Poly<T> core( int n )     { return fx::ring<T>( 0, 0, 0, 3, Plane::XY, n ); }
  template <typename T> Poly<T> meridian( int n ) { return fx::ring<T>( 3, 0, 0, LD(1.5), Plane::XZ, n ); }

}

// ---------------------------------------------------------------------------------
TEST_CASE_FP( hopf_link ) {
  auto const A = hopfA<T>(), B = hopfB<T>();
  expect_lk( A, B, -1 );
  // orientation reversal of one component flips the sign, of both keeps it
  expect_lk( fx::reversed(A), B, +1 );
  expect_lk( A, fx::reversed(B), +1 );
  expect_lk( fx::reversed(A), fx::reversed(B), -1 );
  // mirror image
  expect_lk( fx::mirrored_z(A), fx::mirrored_z(B), +1 );
  // swapped roles
  expect_lk( B, A, -1 );
  // the geometry of the polygon does not matter, only the isotopy class
  for ( int n : { 8, 12, 33, 100 } ) expect_lk( hopfA<T>(n), hopfB<T>(n+3), -1 );
}

TEST_CASE_FP( unlinked_circles ) {
  auto const A = hopfA<T>();
  expect_lk( A, fx::ring<T>( 5,   0, 0, 1, Plane::XZ, 48 ), 0 );    // far away
  expect_lk( A, fx::ring<T>( 2.5L,0, 0, 1, Plane::XZ, 48 ), 0 );    // closer, still apart
  expect_lk( A, fx::ring<T>( 0, 0, LD(0.5), 1, Plane::XY, 48 ), 0 );// stacked, same axis
  expect_lk( A, fx::ring<T>( 0, 0, 0, 2, Plane::XY, 48 ), 0 );      // concentric, coplanar
  expect_lk( A, fx::ring<T>( 0, 0, 3, LD(0.5), Plane::XZ, 48 ), 0 );
  // pierces the disc bounded by A twice, in opposite directions
  expect_lk( A, fx::ring<T>( 0, 0, 0, LD(0.3), Plane::XZ, 48 ), 0 );
}

TEST_CASE_FP( torus_links_and_windings ) {
  // two parallel (p,q) curves: lk = -p q ; (1,k) pairs are the torus links T(2,2k)
  struct PQ { int p, q; };
  for ( PQ c : { PQ{1,1}, PQ{1,2}, PQ{1,3}, PQ{1,4}, PQ{2,1}, PQ{2,3}, PQ{3,2}, PQ{1,-2}, PQ{2,-3}, PQ{1,0} } ) {
    auto const K0 = tcurve<T>( c.p, c.q, 0 );
    auto const K1 = tcurve<T>( c.p, c.q, fx::pi/c.p );
    int const n = fx::torus_n( c.p, c.q );
    expect_lk( K0, K1, -c.p*c.q );
    // the core circle winds q times around the (p,q) curve, the meridian p times
    expect_lk( core<T>(n),     K0, -c.q );
    expect_lk( meridian<T>(n), K0, -c.p );
    // reversing the (p,q) curve flips all of them
    expect_lk( core<T>(n),     fx::reversed(K0), c.q );
    expect_lk( meridian<T>(n), fx::reversed(K0), c.p );
  }
  // opposite chirality: mirror image of the (2,3) pair
  auto const K0 = tcurve<T>( 2, 3, 0 ), K1 = tcurve<T>( 2, 3, fx::pi/2 );
  expect_lk( fx::mirrored_z(K0), fx::mirrored_z(K1), 6 );
  expect_lk( tcurve<T>(2,-3,0), tcurve<T>(2,-3,fx::pi/2), 6 );
  // core circle and meridian circle: Hopf link
  expect_lk( core<T>(100), meridian<T>(100), -1 );
}

TEST_CASE_FP( invariance_under_similarity ) {
  auto const A = hopfA<T>(), B = hopfB<T>();
  auto const K0 = tcurve<T>( 1, 2, 0 ), K1 = tcurve<T>( 1, 2, fx::pi );
  // translation (also of one curve only: only the relative position matters)
  for ( auto s : { std::array<LD,3>{ 1000, -2000, 500 }, std::array<LD,3>{ 0.25L, 0, 0 }, std::array<LD,3>{ -7, 11, -13 } } ) {
    CHECK_EQ( lk_of( fx::translated(A,s[0],s[1],s[2]), fx::translated(B,s[0],s[1],s[2]) ), -1 );
    CHECK_EQ( lk_of( fx::translated(K0,s[0],s[1],s[2]), fx::translated(K1,s[0],s[1],s[2]) ), -2 );
  }
  // scaling, from 1e-3 to 1e3 and, where the exponent range allows, much further
  std::vector<LD> scales = { 1e-3L, 1e-1L, 1, 10, 1e3L };
  if constexpr ( std::is_same_v<T,float> ) { scales.push_back( 1e-20L ); scales.push_back( 1e20L ); }
  else                                     { scales.push_back( 1e-100L ); scales.push_back( 1e100L ); }
  for ( LD s : scales ) {
    CHECK_EQ( lk_of( fx::scaled(A,s), fx::scaled(B,s) ), -1 );
    CHECK_EQ( lk_of( fx::scaled(K0,s), fx::scaled(K1,s) ), -2 );
    // scaling plus translation by the same factor
    CHECK_EQ( lk_of( fx::translated(fx::scaled(A,s),s*5,-s*3,s), fx::translated(fx::scaled(B,s),s*5,-s*3,s) ), -1 );
  }
  // rotations
  for ( LD ang : { LD(0.3), LD(1.1), LD(2.5), LD(-4.0) } ) {
    CHECK_EQ( lk_of( fx::rotated(A,ang), fx::rotated(B,ang) ), -1 );
    CHECK_EQ( lk_of( fx::rotated(K0,ang), fx::rotated(K1,ang) ), -2 );
  }
  // relabelling of the vertices, refinement of the polygons
  CHECK_EQ( lk_of( fx::shifted(A,5), fx::shifted(B,11) ), -1 );
  CHECK_EQ( lk_of( fx::refined(A), fx::refined(fx::refined(B)) ), -1 );
  CHECK_EQ( lk_of( fx::shifted(K0,17), fx::refined(K1) ), -2 );
  // mirror image
  CHECK_EQ( lk_of( fx::mirrored_z(K0), fx::mirrored_z(K1) ), +2 );
}

TEST_CASE_FP( evaluate_fraction_and_counter ) {
  LK::LinkingNumber<T> l(3);
  fx::load( l, 0, hopfA<T>() );
  fx::load( l, 1, hopfB<T>() );
  int lk = 77; T fr = 77;
  unsigned const c0 = l.lk_computed();
  l.evaluate( 0, 1, lk, fr );
  CHECK_EQ( lk, -1 );
  CHECK_EQ( l.lk_computed(), c0+1 );
  // the certified error: positive, far below 1/2 (it is an a-priori bound)
  CHECK( fr > 0 );
  CHECK( fr < T(0.5) );
  LD const eps = std::numeric_limits<T>::epsilon();
  CHECK( LD(fr) >= 48.0L*48.0L*2.829L*eps/(2*fx::pi)*(1-1e-3L) );    // at least c1 per pair
  CHECK( LD(fr) < 1e4L*48*48*eps );
  // deterministic
  int lk2; T fr2;
  l.evaluate( 0, 1, lk2, fr2 );
  CHECK( lk2 == lk && fr2 == fr );
  // finer polygons: more pairs, larger bound
  LK::LinkingNumber<T> f(2);
  fx::load( f, 0, hopfA<T>(96) );
  fx::load( f, 1, hopfB<T>(96) );
  int lk3; T fr3;
  f.evaluate( 0, 1, lk3, fr3 );
  CHECK_EQ( lk3, -1 );
  CHECK( fr3 > fr );
  // evaluate(i,j) and evaluate(j,i): the same integer
  int lk4; T fr4;
  l.evaluate( 1, 0, lk4, fr4 );
  CHECK_EQ( lk4, -1 );
  // empty curve: outputs are written (0), the counter does not move
  unsigned const c1 = l.lk_computed();
  lk = 5; fr = 5;
  l.evaluate( 0, 2, lk, fr );
  CHECK( lk == 0 && fr == 0 );
  CHECK_EQ( l.lk_computed(), c1 );
  // counter: every successful non empty evaluation of every kind counts once
  (void) l.eval( 0, 1 );
  CHECK_EQ( l.lk_computed(), c1+1 );
  l.set_num_threads( 4 );
  (void) l.eval_mt( 0, 1 );
  CHECK_EQ( l.lk_computed(), c1+2 );
  (void) l.eval_mt( 0, 2 );                       // empty: not counted
  CHECK_EQ( l.lk_computed(), c1+2 );
  // a failed evaluation (curve 2 passes through the vertex (1,0,0) of curve 0) is not counted
  l.add_curve( 2, poly4( v3<T>(1,0,-1), v3<T>(1,0,1), v3<T>(T(1.5),0,1), v3<T>(T(1.5),0,-1) ) );
  unsigned const c2 = l.lk_computed();
  CHECK_THROWS( l.eval( 0, 2 ) );
  CHECK_THROWS( l.eval_mt( 0, 2 ) );
  CHECK_EQ( l.lk_computed(), c2 );
  // setup does not touch the counter semantic: increments continue to be monotone
  l.setup( 2 );
  fx::load( l, 0, hopfA<T>() );
  fx::load( l, 1, hopfB<T>() );
  unsigned const c3 = l.lk_computed();
  CHECK_EQ( l.eval(0,1), -1 );
  CHECK_EQ( l.lk_computed(), c3+1 );
}

TEST_CASE_FP( eval_overloads_agree ) {
  using P3 = typename LK::LinkingNumber<T>::pnt3;
  auto const A = hopfA<T>(), B = hopfB<T>();
  std::vector<P3> pa, pb;
  for ( auto const & p : A ) pa.push_back( { p[0], p[1], p[2] } );
  for ( auto const & p : B ) pb.push_back( { p[0], p[1], p[2] } );
  std::vector<T> ca, cb;
  for ( auto const & p : A ) for ( T c : p ) ca.push_back( c );
  for ( auto const & p : B ) for ( T c : p ) cb.push_back( c );
  using Row = T const (*)[3];

  LK::LinkingNumber<T> l(0);                      // too small: eval(a,b) calls setup(2)
  CHECK_EQ( l.eval( pa, pb ), -1 );
  CHECK_NOTHROW( l.eval( 0, 1 ) );
  CHECK_THROWS( l.eval( 0, 2 ) );
  LK::LinkingNumber<T> one(1);
  CHECK_EQ( one.eval( std::span<V3<T> const>(A), std::span<V3<T> const>(B) ), -1 );
  LK::LinkingNumber<T> three(3);
  CHECK_EQ( three.eval( reinterpret_cast<Row>(ca.data()), unsigned(A.size()),
                        reinterpret_cast<Row>(cb.data()), unsigned(B.size()) ), -1 );
  // a bigger object keeps its other curves
  fx::load( three, 2, fx::ring<T>( 9, 0, 0, 1, Plane::XY, 20 ) );
  CHECK_EQ( three.eval( pa, pb ), -1 );
  CHECK_EQ( three.eval( 0, 2 ), 0 );             // curve 2 survived
  CHECK_EQ( three.eval( 1, 2 ), 0 );

  // span<Vec3>: vector<Vec3>, std::array, subspan
  std::vector<V3<T>> va( A.begin(), A.end() ), vb( B.begin(), B.end() );
  CHECK_EQ( three.eval( va, vb ), -1 );
  CHECK_EQ( three.eval( std::span<V3<T> const>(va).first(va.size()), std::span<V3<T> const>(vb) ), -1 );
  // different range types for the two curves
  std::list<P3> lb( pb.begin(), pb.end() );
  CHECK_EQ( three.eval( pa, lb ), -1 );
  CHECK_EQ( three.eval( std::vector<P3>( pa ), lb ), -1 );                        // rvalue
  CHECK_EQ( three.eval( pa | std::views::filter( []( P3 const & ) { return true; } ),
                        pb | std::views::reverse ), +1 );                         // reversed B
  CHECK_EQ( three.eval( pa | std::views::reverse, pb | std::views::reverse ), -1 );
  // user point type converting to T
  std::vector<TPoint<T>> ta, tb;
  for ( auto const & p : A ) ta.push_back( { p[0], p[1], p[2] } );
  for ( auto const & p : B ) tb.push_back( { p[0], p[1], p[2] } );
  CHECK_EQ( three.eval( ta, tb ), -1 );
  if constexpr ( !std::is_same_v<T,float> ) {
    struct D3 { double x, y, z; };
    std::vector<D3> da, db;
    for ( auto const & p : A ) da.push_back( { double(p[0]), double(p[1]), double(p[2]) } );
    for ( auto const & p : B ) db.push_back( { double(p[0]), double(p[1]), double(p[2]) } );
    CHECK_EQ( three.eval( da, db ), -1 );
  }
  // evaluation with empty ranges
  CHECK_EQ( three.eval( std::vector<P3>(), pb ), 0 );
  CHECK_EQ( three.eval( std::span<V3<T> const>(), std::span<V3<T> const>() ), 0 );
  CHECK_EQ( three.eval( reinterpret_cast<Row>(ca.data()), 0u, reinterpret_cast<Row>(cb.data()), 0u ), 0 );
}

TEST_CASE_FP( eval_mt_is_thread_count_independent ) {
  // an integer result must not depend on the number of workers, nor on which
  // evaluation routine is used
  auto const K0 = tcurve<T>( 2, 3, 0 ), K1 = tcurve<T>( 2, 3, fx::pi/2 );
  LK::LinkingNumber<T> l(3);
  fx::load( l, 0, K0 );
  fx::load( l, 1, K1 );
  fx::load( l, 2, core<T>(7) );                  // fewer edges than threads (heptagon, links K0 three times)
  int const ref = l.eval( 0, 1 );
  CHECK_EQ( ref, -6 );
  int const ref2 = l.eval( 2, 0 );
  CHECK_EQ( ref2, -3 );
  for ( unsigned nt : { 1u, 2u, 3u, 4u, 5u, 8u, 16u, 64u, 0u } ) {
    l.set_num_threads( nt );
    CHECK( l.num_threads() >= 1 );
    if ( nt != 0 ) CHECK_EQ( l.num_threads(), nt );
    CHECK_EQ( l.eval_mt( 0, 1 ), ref );
    CHECK_EQ( l.eval_mt( 1, 0 ), ref );
    CHECK_EQ( l.eval_mt( 2, 0 ), ref2 );
    CHECK_EQ( l.eval_mt( 0, 2 ), ref2 );
  }
}

TEST_CASE_FP( a_curve_cannot_be_linked_with_itself ) {
  // L(C,C) would be the writhe (not an integer in general): every entry point
  // refuses i == j, whatever the curve (knotted, planar, empty)
  LK::LinkingNumber<T> l(3);
  fx::load( l, 0, tcurve<T>( 2, 3, 0 ) );
  fx::load( l, 1, hopfA<T>() );
  l.set_num_threads( 2 );
  int lk = 77; T fr = 77;
  unsigned const c0 = l.lk_computed();
  for ( unsigned k : { 0u, 1u, 2u } ) {
    CHECK_THROWS_WITH( l.eval( k, k ), "cannot be linked with itself" );
    CHECK_THROWS_WITH( l.evaluate( k, k, lk, fr ), "use writhe" );
    CHECK_THROWS_WITH( l.eval_mt( k, k ), "cannot be linked with itself" );
    unsigned const idx[] = { k };
    int m[1];
    CHECK_THROWS_WITH( l.evals( idx, 1, idx, 1, m ), "cannot be linked with itself" );
  }
  CHECK_EQ( lk, 77 );                              // outputs untouched
  CHECK_EQ( l.lk_computed(), c0 );
  // out of range is reported as such, also for i == j
  CHECK_THROWS_WITH( l.eval( 3, 3 ), "arguments must be in [0,3)" );
  // one entry on the diagonal spoils the whole matrix: no output, no work
  unsigned const rows[] = { 0, 1 }, cols[] = { 1, 2 };   // entry (1,0): curve 1 vs curve 1
  int mat[4] = { 9, 9, 9, 9 };
  for ( unsigned nt : { 1u, 4u } ) {
    l.set_num_threads( nt );
    CHECK_THROWS_WITH( l.evals( rows, 2, cols, 2, mat ), "against itself" );
  }
  CHECK( mat[0] == 9 && mat[1] == 9 && mat[2] == 9 && mat[3] == 9 );
  CHECK_EQ( l.lk_computed(), c0 );
}

// ---- evals --------------------------------------------------------------------------
namespace {

  // 6 curves:  0 core, 1 meridian, 2 far circle | 3,4,5 = (1,1),(1,2),(1,3) torus curves
  // expected lk(row, col) (rows 0..2, cols 3..5) = { {-1,-2,-3}, {-1,-1,-1}, {0,0,0} }
  template <typename T>
  void
  setup_matrix_case( LK::LinkingNumber<T> & l ) {
    l.setup( 6 );
    fx::load( l, 0, core<T>( 140 ) );
    fx::load( l, 1, meridian<T>( 140 ) );
    fx::load( l, 2, fx::ring<T>( 20, 0, 0, 1, Plane::XY, 30 ) );
    for ( int k = 1; k <= 3; ++k ) fx::load( l, unsigned(2+k), tcurve<T>( 1, k, 0 ) );
  }

  int expected_entry( unsigned row, unsigned col ) {
    static int const E[3][3] = { {-1,-2,-3}, {-1,-1,-1}, {0,0,0} };
    return E[row][col-3];
  }

  struct FunctorMatrix {                      // anything with operator()(i,j)
    unsigned ld; std::vector<int> d;
    FunctorMatrix( unsigned r, unsigned c ) : ld(r), d( std::size_t(r)*c, 99 ) {}
    int & operator () ( unsigned i, unsigned j ) { return d[i+std::size_t(j)*ld]; }
  };

  struct Sentinel {};   // does not provide operator(): evals(..., Sentinel&) must not compile
  template <typename L>
  concept CanEvalsInto = requires( L & l, unsigned const * i, unsigned const * j, Sentinel & m ) { l.evals( i, 1u, j, 1u, m ); };

}

TEST_CASE_FP( evals_column_major_layout ) {
  static_assert( !CanEvalsInto<LK::LinkingNumber<T>> );
  LK::LinkingNumber<T> l(0);
  setup_matrix_case( l );
  unsigned const rows[] = { 0, 1, 2 };
  unsigned const cols[] = { 3, 4, 5 };
  // square 3x3: mat[i + j*ni]
  {
    int mat[9]; for ( int & m : mat ) m = 99;
    l.evals( rows, 3, cols, 3, mat );
    for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 3; ++j )
      CHECK_EQ( mat[i+3*j], expected_entry( rows[i], cols[j] ) );
  }
  // rectangular 3x2 and 2x3, permuted and repeated indices
  {
    unsigned const r2[] = { 1, 0, 1 }, c2[] = { 5, 3 };
    int mat[6]; for ( int & m : mat ) m = 99;
    l.evals( r2, 3, c2, 2, mat );
    for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 2; ++j )
      CHECK_EQ( mat[i+3*j], expected_entry( r2[i], c2[j] ) );
    unsigned const r3[] = { 2, 0 }, c3[] = { 4, 4, 5 };
    int m2[6]; for ( int & m : m2 ) m = 99;
    l.evals( r3, 2, c3, 3, m2 );
    for ( unsigned i = 0; i < 2; ++i ) for ( unsigned j = 0; j < 3; ++j )
      CHECK_EQ( m2[i+2*j], expected_entry( r3[i], c3[j] ) );
  }
  // roles exchanged: columns are the torus curves -> the transposed table up to the symmetry L(a,b)=L(b,a)
  {
    int mat[9];
    l.evals( cols, 3, rows, 3, mat );
    for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 3; ++j )
      CHECK_EQ( mat[i+3*j], expected_entry( rows[j], cols[i] ) );
  }
  // 1 x n and n x 1
  {
    unsigned const r1[] = { 0 };
    int mat[3];
    l.evals( r1, 1, cols, 3, mat );
    CHECK( mat[0] == -1 && mat[1] == -2 && mat[2] == -3 );
    l.evals( cols, 3, r1, 1, mat );
    CHECK( mat[0] == -1 && mat[1] == -2 && mat[2] == -3 );
  }
  // span overload, with an output larger than needed: the tail is untouched
  {
    std::vector<int> big( 12, 77 );
    l.evals( std::span<unsigned const>(rows), std::span<unsigned const>(cols), std::span<int>(big) );
    for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 3; ++j )
      CHECK_EQ( big[i+3*j], expected_entry( rows[i], cols[j] ) );
    for ( std::size_t k = 9; k < 12; ++k ) CHECK_EQ( big[k], 77 );
  }
  // matrix-like object with operator()(i,j)
  {
    FunctorMatrix M( 3, 3 );
    l.evals( rows, 3, cols, 3, M );
    for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 3; ++j )
      CHECK_EQ( M(i,j), expected_entry( rows[i], cols[j] ) );
    FunctorMatrix N( 2, 3 );
    unsigned const r2[] = { 1, 0 };
    l.evals( r2, 2, cols, 3, N );
    for ( unsigned i = 0; i < 2; ++i ) for ( unsigned j = 0; j < 3; ++j )
      CHECK_EQ( N(i,j), expected_entry( r2[i], cols[j] ) );
  }
}

TEST_CASE_FP( evals_threads_counter_and_trivial_cases ) {
  LK::LinkingNumber<T> l(0);
  setup_matrix_case( l );
  unsigned const rows[] = { 0, 1, 2 }, cols[] = { 3, 4, 5 };
  for ( unsigned nt : { 1u, 2u, 3u, 8u, 32u, 0u } ) {
    l.set_num_threads( nt );
    int mat[9] = { 0, 0, 0, 0, 0, 0, 0, 0, 0 };
    unsigned const before = l.lk_computed();
    l.evals( rows, 3, cols, 3, mat );
    // curve 2 is far away: nine non empty evaluations, all counted
    CHECK_EQ( l.lk_computed(), before + 9 );
    for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 3; ++j )
      CHECK_EQ( mat[i+3*j], expected_entry( i, 3+j ) );
  }
  // empty index lists: nothing happens, the output is not touched, even if null
  unsigned const before = l.lk_computed();
  int sentinel = 55;
  l.evals( rows, 0, cols, 3, &sentinel );
  l.evals( rows, 3, cols, 0, &sentinel );
  l.evals( std::span<unsigned const>(), std::span<unsigned const>(), std::span<int>() );
  FunctorMatrix M( 1, 1 );
  l.evals( rows, 0, cols, 0, M );
  CHECK_EQ( sentinel, 55 );
  CHECK_EQ( M(0,0), 99 );
  CHECK_EQ( l.lk_computed(), before );
  // single entry
  int one = 99;
  l.evals( rows+1, 1, cols+2, 1, &one );
  CHECK_EQ( one, -1 );
  // the matrix is consistent with eval / eval_mt
  for ( unsigned i = 0; i < 3; ++i ) for ( unsigned j = 0; j < 3; ++j ) {
    CHECK_EQ( l.eval( rows[i], cols[j] ),    expected_entry( rows[i], cols[j] ) );
    CHECK_EQ( l.eval_mt( rows[i], cols[j] ), expected_entry( rows[i], cols[j] ) );
  }
}

TEST_CASE_FP( evals_error_paths ) {
  LK::LinkingNumber<T> l(0);
  setup_matrix_case( l );
  unsigned const rows[] = { 0, 1 }, cols[] = { 3, 4, 5 };
  // output too small
  int small[5] = { 0, 0, 0, 0, 0 };
  CHECK_THROWS_WITH( l.evals( std::span<unsigned const>(rows), std::span<unsigned const>(cols), std::span<int>(small,5) ),
                     "5 entries, 6 needed" );
  CHECK_THROWS( l.evals( std::span<unsigned const>(rows), std::span<unsigned const>(cols), std::span<int>(small,1) ) );
  // index out of range, from the worker threads
  unsigned const bad[] = { 0, 6 }, bad2[] = { 2, 6 };
  int mat[6];
  for ( unsigned nt : { 1u, 4u } ) {
    l.set_num_threads( nt );
    CHECK_THROWS( l.evals( bad, 2, cols, 3, mat ) );
    CHECK_THROWS( l.evals( rows, 2, bad2, 2, mat ) );
  }
  // intersecting curves inside a matrix evaluation
  l.add_curve( 2, poly4( v3<T>(1,0,-1), v3<T>(1,0,1), v3<T>(T(1.5),0,1), v3<T>(T(1.5),0,-1) ) );
  l.add_curve( 0, hopfA<T>() );
  unsigned const r2[] = { 0, 2 }, c2[] = { 1 };
  int m2[2];
  for ( unsigned nt : { 1u, 4u } ) {
    l.set_num_threads( nt );
    CHECK_THROWS( l.evals( r2, 2, c2, 1, m2 ) );
  }
  FunctorMatrix M( 2, 1 );
  CHECK_THROWS( l.evals( r2, 2, c2, 1, M ) );
  // the object is still usable
  unsigned const ok[] = { 0 };
  int one = 99;
  l.evals( ok, 1, cols, 1, &one );
  CHECK_EQ( one, l.eval( 0, 3 ) );
  CHECK_EQ( one, 0 );
}

// ---- errors of eval / evaluate / eval_mt ---------------------------------------------------
TEST_CASE_FP( index_errors ) {
  LK::LinkingNumber<T> l(2);
  fx::load( l, 0, hopfA<T>() );
  fx::load( l, 1, hopfB<T>() );
  int lk; T fr;
  CHECK_THROWS_WITH( l.evaluate( 2, 0, lk, fr ), "arguments must be in [0,2)" );
  CHECK_THROWS( l.evaluate( 0, 2, lk, fr ) );
  CHECK_THROWS( l.evaluate( 5, 5, lk, fr ) );
  CHECK_THROWS( l.eval( 2, 1 ) );
  CHECK_THROWS( l.eval( 1, 9 ) );
  CHECK_THROWS( l.eval( 0xFFFFFFFFu, 0 ) );
  CHECK_THROWS_WITH( l.eval_mt( 0, 2 ), "eval_mt" );
  CHECK_THROWS( l.eval_mt( 3, 0 ) );
  CHECK_EQ( l.eval( 0, 1 ), -1 );                // still fine
}

TEST_CASE_FP( uncertifiable_input_is_rejected ) {
  Poly<T> const A = hopfA<T>(), B = hopfB<T>();
  LK::LinkingNumber<T> l(2);
  fx::load( l, 0, A );
  l.set_num_threads( 4 );
  int lk; T fr;
  // 1. curves that cross: B' passes through the vertex (1,0,0) of A
  l.add_curve( 1, poly4( v3<T>(1,0,-1), v3<T>(1,0,1), v3<T>(T(1.5),0,1), v3<T>(T(1.5),0,-1) ) );
  CHECK_THROWS( l.eval( 0, 1 ) );
  CHECK_THROWS( l.evaluate( 0, 1, lk, fr ) );
  CHECK_THROWS( l.eval_mt( 0, 1 ) );
  CHECK_THROWS( l.eval( 1, 0 ) );
  // 2. an edge of one curve crosses an edge of the other in their interiors
  l.add_curve( 0, poly4( v3<T>(0,0,0), v3<T>(2,0,0), v3<T>(2,2,0), v3<T>(0,2,0) ) );
  l.add_curve( 1, poly4( v3<T>(1,0,-1), v3<T>(1,0,1), v3<T>(T(1.5),0,1), v3<T>(T(1.5),0,-1) ) );
  CHECK_THROWS( l.eval( 0, 1 ) );
  CHECK_THROWS( l.eval_mt( 0, 1 ) );
  // 3. coplanar overlapping circles: edges cross in the plane
  l.add_curve( 0, fx::ring<T>( 0, 0, 0, 1, Plane::XY, 24 ) );
  l.add_curve( 1, fx::ring<T>( LD(0.5), 0, 0, 1, Plane::XY, 24 ) );
  CHECK_THROWS( l.eval( 0, 1 ) );
  // 4. one curve touches an edge of the other (T-junction)
  l.add_curve( 0, poly4( v3<T>(0,0,0), v3<T>(1,0,0), v3<T>(1,1,0), v3<T>(0,1,0) ) );
  l.add_curve( 1, poly4( v3<T>(T(0.5),0,0), v3<T>(T(0.5),0,1), v3<T>(2,0,1), v3<T>(2,0,0) ) );
  CHECK_THROWS( l.eval( 0, 1 ) );
  // 5. non finite coordinates (checked, never propagated silently)
  T const nan = std::numeric_limits<T>::quiet_NaN(), inf = std::numeric_limits<T>::infinity();
  for ( T bad : { nan, inf, -inf } ) for ( std::size_t k : { std::size_t(0), std::size_t(5), std::size_t(47) } )
    for ( std::size_t c : { std::size_t(0), std::size_t(1), std::size_t(2) } ) {
      Poly<T> Bb = B;
      Bb[k][c] = bad;
      l.add_curve( 0, A );
      fx::load( l, 1, Bb );
      CHECK_THROWS( l.eval( 0, 1 ) );
      CHECK_THROWS( l.eval_mt( 0, 1 ) );
      Poly<T> Ab = A;
      Ab[k][c] = bad;
      fx::load( l, 0, Ab );
      fx::load( l, 1, B );
      CHECK_THROWS( l.eval( 0, 1 ) );
    }
  // 6. segments closer than the certified resolution
  {
    LK::LinkingNumber<T> t(2);
    T const tiny = std::numeric_limits<T>::epsilon()*std::numeric_limits<T>::epsilon();
    t.add_curve( 0, poly4( v3<T>(0,0,0), v3<T>(2,0,0), v3<T>(2,2,0), v3<T>(0,2,0) ) );
    t.add_curve( 1, poly4( v3<T>(1,tiny,-1), v3<T>(1,tiny,1), v3<T>(T(1.5),tiny,1), v3<T>(T(1.5),tiny,-1) ) );
    CHECK_THROWS( t.eval( 0, 1 ) );
  }
  // recovery: nothing is left in a bad state
  fx::load( l, 0, A );
  fx::load( l, 1, B );
  CHECK_EQ( l.eval( 0, 1 ), -1 );
  CHECK_EQ( l.eval_mt( 0, 1 ), -1 );
}

TEST_CASE_FP( open_curve_is_refused ) {
  // an unclosed polyline has a non integer "linking number": the residual is
  // detected (checkSigma) by evaluate, eval, eval_mt and evals
  LK::LinkingNumber<T> l(2);
  fx::load( l, 0, hopfA<T>() );
  Poly<T> const B = hopfB<T>();
  l.reset( 1 );
  for ( std::size_t i = 0; i+1 < B.size(); ++i )       // last edge missing
    l.add_segment( 1, B[i][0], B[i][1], B[i][2], B[i+1][0], B[i+1][1], B[i+1][2], 1 );
  l.set_num_threads( 2 );
  unsigned const c0 = l.lk_computed();
  int lk = 77; T fr = 77;
  CHECK_THROWS_WITH( l.eval_mt( 0, 1 ), "checkSigma" );
  CHECK_THROWS_WITH( l.eval( 0, 1 ), "checkSigma" );
  CHECK_THROWS_WITH( l.eval( 1, 0 ), "checkSigma" );
  CHECK_THROWS_WITH( l.evaluate( 0, 1, lk, fr ), "checkSigma" );
  unsigned const i0[] = { 0 }, j1[] = { 1 };
  int m[1];
  CHECK_THROWS_WITH( l.evals( i0, 1, j1, 1, m ), "checkSigma" );
  CHECK_EQ( l.lk_computed(), c0 );                 // refused results are not counted
}

TEST_CASE_FP( weighted_linking_result_out_of_int_range ) {
  if constexpr ( std::numeric_limits<T>::digits < 53 ) return;
  LK::LinkingNumber<T> l(2);
  l.set_num_threads(3);
  auto load = [&]( unsigned slot, Poly<T> const & points, int weight ) {
    l.reset(slot);
    for ( std::size_t i = 0; i < points.size(); ++i ) {
      auto const & p = points[i];
      auto const & q = points[(i+1)%points.size()];
      l.add_segment( slot, p[0],p[1],p[2], q[0],q[1],q[2], weight );
    }
  };
  auto const a = hopfA<T>(8), b = hopfB<T>(8);
  int const lo = std::numeric_limits<int>::min();
  for ( int weight : { 50000, -50000, lo } ) {
    load( 0, a, weight );
    load( 1, b, weight == lo ? 1 : 50000 );
    int lk = 0;
    T err = 0;
    unsigned const rows[]{0}, cols[]{1};
    CHECK_THROWS_WITH( l.evaluate(0,1,lk,err), "range" );
    CHECK_THROWS_WITH( l.eval(0,1), "range" );
    CHECK_THROWS_WITH( l.eval_mt(0,1), "range" );
    CHECK_THROWS_WITH( l.evals(rows,1,cols,1,&lk), "range" );
  }
  CHECK_EQ( l.lk_computed(), 0u );
  load( 1, b, -1 );
  CHECK_EQ( l.eval(0,1), lo );
  CHECK_EQ( l.eval_mt(1,0), lo );
  load( 0, a, std::numeric_limits<int>::max() );
  CHECK_EQ( l.eval(0,1), std::numeric_limits<int>::max() );
}

TEST_CASE_FP( coincident_vertices_in_distinct_slots ) {
  LK::LinkingNumber<T> l(2);
  l.set_num_threads(2);
  fx::load( l, 0, hopfA<T>(8) );
  fx::load( l, 1, hopfA<T>(8) );
  CHECK_THROWS( l.eval(0,1) );
  CHECK_THROWS( l.eval_mt(0,1) );
}

LKT_MAIN( "test_lk" )
