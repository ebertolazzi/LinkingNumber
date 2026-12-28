// Matrix of linking numbers (evals) and error handling.
#include "linking_number.hh"
#include <cmath>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

// first line of an LK::Error message (the full text lists the offending coordinates)
static std::string first_line( LK::Error const & e ) {
  std::string s = e.what();
  return s.substr( 0, s.find('\n') );
}

struct MyPoint { double x, y, z; };      // any type with x, y, z works

static std::vector<MyPoint>
ring( double cx, bool xy, int n = 60 ) { // unit circle centred at (cx,0,0)
  std::vector<MyPoint> v;
  for ( int i = 0; i < n; ++i ) {
    double t = 2 * std::numbers::pi * i / n;
    v.push_back( xy ? MyPoint{ cx+std::cos(t), std::sin(t), 0 }
                    : MyPoint{ cx+std::cos(t), 0, std::sin(t) } );
  }
  return v;
}

int main() {
  LK::LinkingNumber<double> lk( 3 );
  lk.add_curve( 0, ring( 0, true  ) );   // A
  lk.add_curve( 1, ring( 1, false ) );   // B, linked with A
  lk.add_curve( 2, ring( 5, false ) );   // C, far away

  unsigned const rows[] = { 0 }, cols[] = { 1, 2 };
  int mat[2];                            // 1 x 2, column major: mat[i+j*ni]
  lk.evals( rows, 1, cols, 2, mat );     // lk(A,B), lk(A,C), computed in parallel
  std::cout << "lk(A,B) = " << mat[0] << ", lk(A,C) = " << mat[1] << '\n';

  try { (void) lk.eval( 0, 0 ); }             // a curve cannot be linked with itself
  catch ( LK::Error const & e ) { std::cout << "error: " << e.what() << '\n'; }

  // two curves that intersect: no certificate is possible
  lk.add_curve( 0, std::vector<MyPoint>{ {0,0,0}, {2,0,0}, {2,2,0}, {0,2,0} } );
  lk.add_curve( 1, std::vector<MyPoint>{ {1,0,-1}, {1,0,1}, {1.5,0,1}, {1.5,0,-1} } );
  try { (void) lk.eval( 0, 1 ); }
  catch ( LK::Error const & e ) { std::cout << "error: " << first_line(e) << '\n'; }
}
