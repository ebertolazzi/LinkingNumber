// fln_discretize: run the potential link search and the discretization of
// Qu & James, "Fast Linking Numbers for Topology Verification of Loopy
// Structures" (ACM TOG 40(4), 2021), exactly as
// VerifyCurves::LinkingNumberCertificate::ComputeFromModel does it, and write
//   * the discretized closed polylines to a PL type BCC file,
//   * the unique candidate pairs (i<j, 0-based, one "i,j" per line) found on
//     the discretized curves, i.e. the pairs whose linking number their
//     Barnes-Hut / direct summation stage evaluates.
//
// Usage: fln_discretize in.bcc out_pl.bcc pairs.txt
//
// Built by bench/CMakeLists.txt against the sources of external/fastlinkingnumbers
// (read only).  The last line of stdout is machine readable:
//   FLN_DISCRETIZE curves=.. segments_in=.. segments_out=.. pairs=.. t_pls_ms=.. t_disc_ms=.. t_pairs_ms=..

#include "curve.h"
#include "discretize.h"
#include "model.h"
#include "potential_link_search.h"

#include <chrono>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iostream>
#include <string>
#include <utility>
#include <vector>

using namespace VerifyCurves;
using clk = std::chrono::steady_clock;

static double ms( clk::time_point a, clk::time_point b ) {
  return std::chrono::duration<double,std::milli>( b - a ).count();
}

int main( int argc, char ** argv ) {
  if ( argc != 4 ) {
    std::cerr << "usage: " << argv[0] << " in.bcc out_pl.bcc pairs.txt\n";
    return 2;
  }
  try {
    Model model;
    model.ImportFromFile( argv[1] );
    std::vector<Curve> const & curves = model.GetCurves();
    long long segments_in = 0;
    for ( Curve const & c : curves ) segments_in += c.num_segments();

    // same sequence as LinkingNumberCertificate::ComputeFromModel( discretize = true )
    auto t0 = clk::now();
    PrecomputeCurveBoundingBoxes( curves );
    std::vector<std::vector<int>> potential_links = GetPotentialLinksListPerCurve( curves );
    auto t1 = clk::now();
    std::vector<Curve> discretized = Discretize( curves, potential_links );
    auto t2 = clk::now();
    // unique pairs of the discretized curves (bounding boxes cached by Discretize)
    std::vector<std::pair<int,int>> pairs = GetPotentialLinksUniqueList( discretized );
    auto t3 = clk::now();

    long long segments_out = 0;
    for ( Curve const & c : discretized ) segments_out += c.num_segments();

    Model out;
    out.GetCurves() = discretized;
    out.ExportToFile( argv[2] );

    std::ofstream fp( argv[3] );
    if ( !fp ) { std::cerr << "cannot write " << argv[3] << "\n"; return 1; }
    for ( auto const & p : pairs ) fp << p.first << ',' << p.second << '\n';
    fp.close();

    std::printf(
      "FLN_DISCRETIZE curves=%zu segments_in=%lld segments_out=%lld pairs=%zu "
      "t_pls_ms=%.3f t_disc_ms=%.3f t_pairs_ms=%.3f\n",
      curves.size(), segments_in, segments_out, pairs.size(),
      ms(t0,t1), ms(t1,t2), ms(t2,t3)
    );
  } catch ( std::exception const & e ) {
    std::cerr << "fln_discretize: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
