/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2018
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

#include "mex_utils.hh"

#include <algorithm>
#include <cstdint>
#include <string>
#include <vector>

// MATLAB entry point: [L,err] = lk(p1,p2,...,pn [,'DropClosing',tf])
void
mexFunction(
  int             nlhs,
  mxArray       * plhs[],
  int             nrhs,
  mxArray const * prhs[]
) {
  using namespace LK;
  using namespace LK::mex;

  guarded( "lk", [&]() {

    if ( nlhs > 2 )
      throw MexError( "nargout", "lk: at most 2 output arguments allowed, found " + std::to_string(nlhs) );

    Options opt;
    int const ncurves = parse_options( nrhs, prhs, opt );

    if ( ncurves < 2 )
      throw MexError(
        "nargin",
        "lk: at least 2 curves required, [L,err] = lk(p1,p2,...,pn [,'DropClosing',tf])"
      );

    LinkingNumber<double> lk( static_cast<unsigned>(ncurves) );
    for ( int k = 0; k < ncurves; ++k )
      load_curve( lk, static_cast<unsigned>(k), read_points( prhs[k], k+1, opt ) );

    std::size_t const n = static_cast<std::size_t>(ncurves);
    // diagonal L(i,i) = 0 by definition: evaluate() refuses i == j, only i < j is asked
    std::vector<int64_t> L( n*n, 0 );
    std::vector<double>  E( n*n, 0 );

    for ( unsigned i = 0; i < n; ++i ) {
      for ( unsigned j = i+1; j < n; ++j ) {
        int    lknum = 0;
        double err   = 0;
        lk.evaluate( i, j, lknum, err );
        L[i+j*n] = L[j+i*n] = lknum;
        E[i+j*n] = E[j+i*n] = err;
      }
    }

    plhs[0] = mxCreateNumericMatrix( n, n, mxINT64_CLASS, mxREAL );
    std::copy( L.begin(), L.end(), mxGetInt64s( plhs[0] ) );
    if ( nlhs > 1 ) {
      plhs[1] = mxCreateDoubleMatrix( n, n, mxREAL );
      std::copy( E.begin(), E.end(), mxGetDoubles( plhs[1] ) );
    }
  } );
}
