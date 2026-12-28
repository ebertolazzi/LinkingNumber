// Hopf link, certified linking number, error fraction, writhe of a trefoil.
#include "linking_number.hh"
#include <cmath>
#include <iostream>
#include <numbers>
#include <vector>

int main() {
  constexpr int N = 100;
  std::vector<LK::Vec3<double>> a, b;
  for ( int k = 0; k < N; ++k ) {
    double t = 2 * std::numbers::pi * k / N;
    a.push_back( { std::cos(t),     std::sin(t), 0         } ); // circle in the xy plane
    b.push_back( { 1 + std::cos(t), 0,           std::sin(t) } ); // circle in the xz plane
  }

  LK::LinkingNumber<double> lk( 2 );     // room for two curves
  lk.add_curve( 0, a );                  // closed polygon, N segments
  lk.add_curve( 1, b );

  int    L;
  double fraction;
  lk.evaluate( 0, 1, L, fraction );      // returns the bound; eval() would throw if fraction >= 1/2
  std::cout << "lk = " << L << ", fraction = " << fraction
            << ( fraction < 0.5 ? " (certified)" : " (NOT certified)" ) << '\n';
  std::cout << "eval    = " << lk.eval( 0, 1 )    << '\n';   // throws if not certified
  std::cout << "eval_mt = " << lk.eval_mt( 0, 1 ) << " ("
            << lk.num_threads() << " threads)\n";

  // writhe of a trefoil knot, 200 vertices
  LK::LinkingNumber<double> kn( 1 );
  for ( int k = 0; k < 200; ++k ) {
    double t = 2 * std::numbers::pi * k / 200;
    if ( k == 0 ) kn.init_curve( 0, std::sin(t)+2*std::sin(2*t), std::cos(t)-2*std::cos(2*t), -std::sin(3*t) );
    else          kn.add_point( 0, std::sin(t)+2*std::sin(2*t), std::cos(t)-2*std::cos(2*t), -std::sin(3*t) );
  }
  kn.close_curve( 0 );
  double err;
  double W = kn.writhe( 0, err );
  std::cout << "writhe = " << W << " +- " << err << '\n';
}
