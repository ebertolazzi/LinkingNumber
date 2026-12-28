// Vec3 helpers (norm3, dot3, dist3, cross), detail::to_u64_saturated, Constants,
// Error and the concepts PointLike / PointRange.
#include "linking_number.hh"
#include "check.hh"

#include <array>
#include <cstdint>
#include <limits>
#include <list>
#include <map>
#include <span>
#include <type_traits>
#include <vector>

namespace {

  struct XYZd { double x, y, z; };
  struct XYZf { float  x, y, z; };
  struct XYZi { int    x, y, z; };
  struct XY   { double x, y; };
  struct Priv { double x, y; private: double z; };
  struct StrPt { std::string x, y, z; };

  // ---- concepts (compile time) --------------------------------------------------
  static_assert(  LK::PointLike<XYZd,double> );
  static_assert(  LK::PointLike<XYZf,double> );     // float -> double converts
  static_assert(  LK::PointLike<XYZd,float>  );     // narrowing is allowed (convertible_to)
  static_assert(  LK::PointLike<XYZi,double> );
  static_assert(  LK::PointLike<XYZd,long double> );
  static_assert( !LK::PointLike<XY,double> );
  static_assert( !LK::PointLike<Priv,double> );
  static_assert( !LK::PointLike<StrPt,double> );
  static_assert( !LK::PointLike<std::array<double,3>,double> );
  static_assert( !LK::PointLike<double,double> );
  static_assert(  LK::PointLike<LK::LinkingNumber<float>::pnt3,float> );
  static_assert(  LK::PointLike<LK::LinkingNumber<long double>::pnt3,long double> );

  static_assert(  LK::PointRange<std::vector<XYZd>,double> );
  static_assert(  LK::PointRange<std::vector<XYZd> const &,double> );
  static_assert(  LK::PointRange<std::list<XYZf>,double> );
  static_assert(  LK::PointRange<std::span<XYZd const>,double> );
  static_assert(  LK::PointRange<XYZd[4],double> );
  static_assert( !LK::PointRange<std::vector<XY>,double> );
  static_assert( !LK::PointRange<std::vector<LK::Vec3<double>>,double> );
  static_assert( !LK::PointRange<XYZd,double> );          // a point is not a range
  static_assert( !LK::PointRange<std::map<int,XYZd>,double> );

  // ---- Vec3 alias, Error, class properties ---------------------------------------
  static_assert( std::is_same_v<LK::Vec3<double>,std::array<double,3>> );
  static_assert( std::is_base_of_v<std::runtime_error,LK::Error> );
  static_assert( std::is_aggregate_v<LK::LinkingNumber<double>::pnt3> );
  static_assert( !std::is_copy_constructible_v<LK::LinkingNumber<float>> );
  static_assert( !std::is_copy_assignable_v<LK::LinkingNumber<long double>> );
  static_assert( std::is_default_constructible_v<LK::Angle<double>> );
  static_assert( std::is_default_constructible_v<LK::BigAngle<float>> );
  static_assert( std::is_base_of_v<LK::Constants<double>,LK::Angle<double>> );
  static_assert( std::is_same_v<LK::Angle<float>::real_type,float> );
  static_assert( std::is_same_v<LK::BigAngle<long double>::int_type,int> );
  static_assert( std::is_same_v<LK::LinkingNumber<double>::real_type,double> );
  static_assert( noexcept( LK::norm3( std::declval<LK::Vec3<double> const &>() ) ) );
  static_assert( noexcept( LK::dot3 ( std::declval<LK::Vec3<float>  const &>(), std::declval<LK::Vec3<float> const &>() ) ) );

  // dot3 and cross are constexpr
  constexpr LK::Vec3<double> ex{1,0,0}, ey{0,1,0}, ez{0,0,1};
  static_assert( LK::dot3(ex,ey) == 0 && LK::dot3(ex,ex) == 1 );
  static_assert( LK::cross(ex,ey) == ez );
  static_assert( LK::cross(ey,ex) == LK::Vec3<double>{0,0,-1} );
  static_assert( LK::cross(ex,ex) == LK::Vec3<double>{0,0,0} );

  // ---- Constants -------------------------------------------------------------------
  static_assert( LK::Constants<float>::u_epsi == std::numeric_limits<float>::epsilon() );
  static_assert( LK::Constants<long double>::u_epsi_y == 20.257L*std::numeric_limits<long double>::epsilon() );
  static_assert( LK::Constants<float>::I_max  == LK::detail::to_u64_saturated( 1.570796327f/std::numeric_limits<float>::epsilon() ) );
  static_assert( LK::Constants<double>::I_max == LK::detail::to_u64_saturated( 1.570796327/std::numeric_limits<double>::epsilon() ) );

  template <typename T> using V3 = LK::Vec3<T>;
  // (function call syntax: commas of a braced list would split macro arguments)
  template <typename T> V3<T> v3( T a, T b, T c ) { return V3<T>{ a, b, c }; }

}

TEST_CASE_FP( constants ) {
  using C = LK::Constants<T>;
  T const eps = std::numeric_limits<T>::epsilon();
  CHECK_EQ( C::u_epsi, eps );
  CHECK_EQ( C::u_epsi_x, T(57.515)*eps );
  CHECK_EQ( C::u_epsi_y, T(20.257)*eps );
  CHECK( C::u_epsi_x > C::u_epsi_y && C::u_epsi_y > C::u_epsi );
  // I_max*eps ~ pi/2: the number of rounding errors that can be accumulated
  CHECK( C::I_max > 1000 );
  CHECK( C::I_max < std::numeric_limits<std::uint64_t>::max() );    // not saturated
  CHECK_NEAR( static_cast<long double>(C::I_max)*eps, 1.570796327L, 1e-6L );
}

TEST_CASE( constants_precision_ordering ) {
  CHECK( LK::Constants<float>::I_max < LK::Constants<double>::I_max );
  CHECK( LK::Constants<double>::I_max < LK::Constants<long double>::I_max
         || sizeof(long double) == sizeof(double) );
}

TEST_CASE_FP( to_u64_saturated ) {
  using LK::detail::to_u64_saturated;
  constexpr std::uint64_t umax = std::numeric_limits<std::uint64_t>::max();
  CHECK_EQ( to_u64_saturated( T(0) ),      std::uint64_t(0) );
  CHECK_EQ( to_u64_saturated( T(0.999) ),  std::uint64_t(0) );    // truncation
  CHECK_EQ( to_u64_saturated( T(1) ),      std::uint64_t(1) );
  CHECK_EQ( to_u64_saturated( T(1.999) ),  std::uint64_t(1) );
  CHECK_EQ( to_u64_saturated( T(1e6) ),    std::uint64_t(1000000) );
  CHECK_EQ( to_u64_saturated( T(4294967296.0) ), std::uint64_t(1)<<32 );
  // 2^63 is exactly representable and below the saturation threshold
  T const two63 = T(4294967296.0)*T(2147483648.0);
  CHECK_EQ( to_u64_saturated( two63 ), std::uint64_t(1)<<63 );
  // largest T strictly below 2^64 converts exactly (no saturation)
  T const two64 = T(4294967296.0)*T(4294967296.0);
  T const below = std::nextafter( two64, T(0) );
  CHECK_EQ( to_u64_saturated( below ), static_cast<std::uint64_t>(below) );
  // saturation at and beyond 2^64, including infinity
  CHECK_EQ( to_u64_saturated( two64 ), umax );
  CHECK_EQ( to_u64_saturated( two64*2 ), umax );
  CHECK_EQ( to_u64_saturated( std::numeric_limits<T>::max() ), umax );
  CHECK_EQ( to_u64_saturated( std::numeric_limits<T>::infinity() ), umax );
  // usable in constant expressions
  static_assert( LK::detail::to_u64_saturated( T(7.5) ) == 7 );
  static_assert( LK::detail::to_u64_saturated( std::numeric_limits<T>::max() ) == std::numeric_limits<std::uint64_t>::max() );
}

TEST_CASE_FP( norm3 ) {
  T const eps = std::numeric_limits<T>::epsilon();
  CHECK_EQ( LK::norm3( v3<T>(0,0,0) ), T(0) );
  CHECK_EQ( LK::norm3( v3<T>(3,4,0) ),  T(5) );
  CHECK_EQ( LK::norm3( v3<T>(-3,0,4) ), T(5) );
  CHECK_EQ( LK::norm3( v3<T>(0,-12,5) ), T(13) );
  CHECK_NEAR( LK::norm3( v3<T>(2,3,6) ), 7, 2*eps*7 );
  CHECK_NEAR( LK::norm3( v3<T>(1,1,1) ), std::sqrt(static_cast<long double>(3)), 2*eps*2 );
  // sign invariance
  CHECK_EQ( LK::norm3( v3<T>(-1,2,-3) ), LK::norm3( v3<T>(1,-2,3) ) );
  // no overflow / underflow in the intermediate squares
  T const big = std::numeric_limits<T>::max()/4;
  T const nb  = LK::norm3( v3<T>(big,big,big) );
  CHECK( std::isfinite(nb) );
  CHECK_NEAR( nb/big, std::sqrt(static_cast<long double>(3)), 4*eps*2 );
  T const tiny = std::numeric_limits<T>::min();
  CHECK_NEAR( LK::norm3( v3<T>(tiny,tiny,tiny) )/tiny, std::sqrt(static_cast<long double>(3)), 4*eps*2 );
  T const den = std::numeric_limits<T>::denorm_min();
  CHECK( LK::norm3( v3<T>(den,0,0) ) == den );
  // non finite
  CHECK( std::isinf( LK::norm3( v3<T>(std::numeric_limits<T>::infinity(),0,0) ) ) );
  CHECK( std::isinf( LK::norm3( v3<T>(std::numeric_limits<T>::quiet_NaN(),
                                      std::numeric_limits<T>::infinity(),0) ) ) );   // hypot(inf,NaN)=inf
  CHECK( std::isnan( LK::norm3( v3<T>(std::numeric_limits<T>::quiet_NaN(),1,1) ) ) );
}

TEST_CASE_FP( dot3 ) {
  CHECK_EQ( LK::dot3( v3<T>(1,2,3), v3<T>(4,-5,6) ), T(12) );
  CHECK_EQ( LK::dot3( v3<T>(1,0,0), v3<T>(0,1,0) ), T(0) );
  CHECK_EQ( LK::dot3( v3<T>(1,2,3), v3<T>(4,-5,6) ), LK::dot3( v3<T>(4,-5,6), v3<T>(1,2,3) ) );
  CHECK_EQ( LK::dot3( v3<T>(0,0,0), v3<T>(7,8,9) ), T(0) );
  V3<T> const v{ T(0.5), T(-2), T(4) };
  CHECK_EQ( LK::dot3( v, v ), T(0.25)+4+16 );
  CHECK_NEAR( std::sqrt( static_cast<long double>(LK::dot3( v, v )) ), LK::norm3( v ), 4*std::numeric_limits<T>::epsilon()*4.5 );
  // bilinearity (exact for small integers)
  V3<T> const a{1,2,3}, b{-2,0,5}, c{4,4,-1};
  V3<T> const bc{ b[0]+c[0], b[1]+c[1], b[2]+c[2] };
  CHECK_EQ( LK::dot3( a, bc ), LK::dot3( a, b ) + LK::dot3( a, c ) );
  CHECK( std::isnan( LK::dot3( v3<T>(std::numeric_limits<T>::quiet_NaN(),0,0), v3<T>(1,1,1) ) ) );
}

TEST_CASE_FP( dist3 ) {
  T const eps = std::numeric_limits<T>::epsilon();
  V3<T> const a{1,2,3}, b{4,6,3};
  CHECK_EQ( LK::dist3( a, b ), T(5) );
  CHECK_EQ( LK::dist3( b, a ), T(5) );
  CHECK_EQ( LK::dist3( a, a ), T(0) );
  CHECK_EQ( LK::dist3( a, b ), LK::norm3( v3<T>(3,4,0) ) );
  // triangle inequality (small integers)
  V3<T> const c{-1,0,7};
  CHECK( LK::dist3( a, c ) <= LK::dist3( a, b ) + LK::dist3( b, c ) );
  // no overflow in the squares
  T const big = std::numeric_limits<T>::max()/4;
  CHECK( std::isfinite( LK::dist3( v3<T>(big,big,big), v3<T>(-big,-big,-big) ) ) );
  CHECK_NEAR( LK::dist3( v3<T>(big,0,0), v3<T>(-big,0,0) )/big, 2, 4*eps );
  // difference of close points is exact (Sterbenz)
  T const x = 1, y = 1+eps;
  CHECK_EQ( LK::dist3( v3<T>(x,0,0), v3<T>(y,0,0) ), eps );
  CHECK( std::isnan( LK::dist3( v3<T>(std::numeric_limits<T>::quiet_NaN(),0,0), a ) ) );
}

TEST_CASE_FP( cross ) {
  V3<T> const a{1,2,3}, b{4,5,6};
  V3<T> const c = LK::cross( a, b );
  CHECK_EQ( c[0], T(-3) );
  CHECK_EQ( c[1], T(6) );
  CHECK_EQ( c[2], T(-3) );
  // output-parameter overload gives the same result
  V3<T> d{ 99, 99, 99 };
  LK::cross( a, b, d );
  CHECK( d == c );
  // anticommutative, orthogonal to the factors, zero on parallel vectors
  V3<T> const e = LK::cross( b, a );
  CHECK( e[0] == -c[0] && e[1] == -c[1] && e[2] == -c[2] );
  CHECK_EQ( LK::dot3( c, a ), T(0) );
  CHECK_EQ( LK::dot3( c, b ), T(0) );
  V3<T> const z = LK::cross( a, v3<T>(2,4,6) );
  CHECK( z == v3<T>(0,0,0) );
  CHECK( LK::cross( v3<T>(1,0,0), v3<T>(0,1,0) ) == v3<T>(0,0,1) );
  CHECK( LK::cross( v3<T>(0,1,0), v3<T>(0,0,1) ) == v3<T>(1,0,0) );
  CHECK( LK::cross( v3<T>(0,0,1), v3<T>(1,0,0) ) == v3<T>(0,1,0) );
  // Lagrange identity |a x b|^2 = |a|^2|b|^2 - (a.b)^2 (integers: exact)
  CHECK_EQ( LK::dot3(c,c), LK::dot3(a,a)*LK::dot3(b,b) - LK::dot3(a,b)*LK::dot3(a,b) );
  // aliasing-free in-place use through the value overload
  V3<T> w = LK::cross( a, a );
  CHECK( w == v3<T>(0,0,0) );
  // propagation of NaN
  V3<T> const n = LK::cross( v3<T>(std::numeric_limits<T>::quiet_NaN(),0,0), b );
  CHECK( std::isnan(n[1]) || std::isnan(n[2]) );
}

TEST_CASE( error_class ) {
  try { throw LK::Error( "boom" ); }
  catch ( std::runtime_error const & e ) { CHECK( std::string(e.what()) == "boom" ); }
  try { throw LK::Error( std::string("msg") ); }
  catch ( LK::Error const & e ) { CHECK( std::string(e.what()) == "msg" ); }
}

LKT_MAIN( "test_vec3" )
