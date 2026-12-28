// Writhe and linking number of small polygons, single precision.
#include "linking_number.hh"
#include "check.hh"

#include <cmath>
#include <iostream>
#include <vector>

namespace {
  using LK_class = LK::LinkingNumber<float>;
}

int
main() {

  LK_class lk(3);

  lk.reset(0);
  lk.reset(1);
  lk.reset(2);

  // user defined point type (members x, y, z)
  std::vector<LK_class::pnt3> c1 = {
    {0,0,0}, {1,0,0}, {1,1,0}, {0,1,0}
  };

  // square traversed twice: weights are all 1 so the curve is wound twice
  std::vector<LK_class::pnt3> c2 = {
    {0.5f,0.5f,-1}, {0.5f,0.5f,1}, {1.5f,1.5f,1}, {1.5f,1.5f,-1},
    {0.5f,0.5f,-1}, {0.5f,0.5f,1}, {1.5f,1.5f,1}, {1.5f,1.5f,-1}
  };

  LK_class::real_type err = -1;

  int const L = lk.eval( c1, c2 );
  std::cout << "lk = " << L << '\n';
  CHECK( L == 2 );

  float const w0 = lk.writhe( 0, err );
  std::cout << "wh(0) = " << w0 << '\n';
  CHECK( std::abs(w0) < 1e-6f );
  CHECK( err >= 0 && err < 1 );

  float const w1 = lk.writhe( 1, err );
  std::cout << "wh(1) = " << w1 << '\n';
  CHECK( std::abs(w1) < 1e-6f );

  int const ncurve = 2;

  lk.init_curve( ncurve, 0.0f, 1.0f, 0.0f );
  lk.add_point( ncurve, 0.0f, 0.0f,-1.0f );
  lk.add_point( ncurve, 0.0f, 0.0f, 1.0f );
  lk.add_point( ncurve, 1.0f, 0.0f, 0.0f );
  lk.add_point( ncurve,-1.0f,-1.0f, 0.0f );
  lk.close_curve( ncurve );
  float w2 = lk.writhe( ncurve, err );
  std::cout << "wh(2) = " << w2 << '\n';
  CHECK( std::abs(w2 - (-0.920226f)) < 1e-5f );
  float w2mt = lk.writhe_mt( ncurve, err );
  CHECK( std::abs(w2mt - w2) < 1e-5f );

  lk.init_curve( ncurve, 0.0f, 1.1f, 0.0f );
  lk.add_point( ncurve, 0.0f, 0.0f,-1.0f );
  lk.add_point( ncurve, 0.0f, 0.0f, 1.0f );
  lk.add_point( ncurve, 1.0f, 0.0f, 0.0f );
  lk.add_point( ncurve,-1.0f,-1.0f, 0.0f );
  lk.close_curve( ncurve );
  w2 = lk.writhe( ncurve, err );
  std::cout << "wh(2) = " << w2 << '\n';
  CHECK( std::abs(w2 - (-0.916764f)) < 1e-5f );
  w2mt = lk.writhe_mt( ncurve, err );
  CHECK( std::abs(w2mt - w2) < 1e-5f );

  return lktest::finish("test2");
}
