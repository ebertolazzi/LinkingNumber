// Linking number of perturbed polygonal curves (rosette vs 5-foil knot)
// and of the classical 1231-fold winding example.
#include "linking_number.hh"
#include "check.hh"

#include <cmath>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <vector>

namespace {

  constexpr double SCALE = 1.12121e+3;

  using LK_class = LK::LinkingNumber<double>;

  void
  circle( LK_class & lk, unsigned ncurve, int N, lktest::Lcg & rng ) {
    double dt = 2*std::numbers::pi/N;
    for ( int i = 0; i < N; ++i ) {
      double theta = dt*i;
      double x = 2.5*std::cos(3*theta);
      double y = 2.5*std::sin(3*theta);
      double z = 0;
      x += 1e-2*rng.next(25); // artificial perturbation
      y += 1e-2*rng.next(25);
      z += 1e-2*rng.next(25);
      lk.add_point( ncurve, x*SCALE, y*SCALE, z*SCALE );
    }
    lk.close_curve( ncurve );
  }

  void
  pnts5foil( LK_class & lk, unsigned ncurve, int N, lktest::Lcg & rng ) {
    double dt = 2*std::numbers::pi/N;
    for ( int i = 0; i < N; ++i ) {
      double theta = dt*i;
      double x = (7.0/3.0)*std::sin(2*theta)-(2.0/3.0)*std::sin(3*theta);
      double y = (7.0/3.0)*std::cos(2*theta)+(2.0/3.0)*std::cos(3*theta);
      double z = 2*std::sin(5*theta);
      x += 1e-2*rng.next(25); // artificial perturbation
      y += 1e-2*rng.next(25);
      z += 1e-2*rng.next(25);
      lk.add_point( ncurve, x*SCALE, y*SCALE, z*SCALE );
    }
    lk.close_curve( ncurve );
  }

  struct Expected { int nseg; int lk; };

  // regression values (computed with the original implementation, same data)
  constexpr Expected expected[] = {
    {10,3},
    {20,-15},
    {40,-15},
    {80,-15},
    {160,-15},
    {320,-15},
    {640,-15},
  };

}

int
main() {

  LK_class lk(2);

  for ( Expected const & ex : expected ) {
    lktest::Lcg rng;
    lk.reset(0);
    lk.reset(1);
    circle  ( lk, 0, ex.nseg, rng );
    pnts5foil( lk, 1, ex.nseg, rng );
    int const v = lk.eval(0,1);
    std::cout << "nseg = " << ex.nseg << "  lk = " << v << '\n';
    CHECK( v == ex.lk );
    CHECK( lk.eval(1,0) == v );     // symmetry
    CHECK( lk.eval_mt(0,1) == v );  // multi-threaded version
  }

  // two closed curves, the second winds 1231 times around the first
  constexpr std::size_t nseg = 10000;
  std::vector<LK::Vec3<double>> curve1(nseg), curve2(nseg);
  for ( std::size_t i = 0; i < nseg; ++i ) {
    double s = double(i)/double(nseg-1);
    curve1[i] = { std::cos( s*2*std::numbers::pi ),
                  std::sin( s*2*std::numbers::pi ), 0 };
    curve2[i] = { 0,
                  1+std::cos( -s*2*1231*std::numbers::pi ),
                    std::sin( -s*2*1231*std::numbers::pi ) };
  }

  lk.add_curve( 0, curve1 );
  lk.add_curve( 1, curve2 );
  int const v = lk.eval_mt(0,1);
  std::cout << "lk (1231 expected) = " << v << '\n';
  CHECK( v == 1231 );
  CHECK( lk.eval(0,1)    == 1231 );   // single thread
  CHECK( lk.eval_mt(1,0) == 1231 );

  return lktest::finish("test1");
}
