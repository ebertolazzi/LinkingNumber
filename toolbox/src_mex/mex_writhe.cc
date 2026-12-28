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
#include <string>
#include <vector>

// MATLAB entry point: [W,err] = writhe(p1,p2,...,pn [,'DropClosing',tf])
void
mexFunction(
  int             nlhs,
  mxArray       * plhs[],
  int             nrhs,
  mxArray const * prhs[]
) {
  using namespace LK;
  using namespace LK::mex;

  guarded( "writhe", [&]() {

    if ( nlhs > 2 )
      throw MexError( "nargout", "writhe: at most 2 output arguments allowed, found " + std::to_string(nlhs) );

    Options opt;
    int const ncurves = parse_options( nrhs, prhs, opt );

    if ( ncurves < 1 )
      throw MexError(
        "nargin",
        "writhe: at least 1 curve required, [W,err] = writhe(p1,p2,...,pn [,'DropClosing',tf])"
      );

    LinkingNumber<double> lk( static_cast<unsigned>(ncurves) );
    for ( int k = 0; k < ncurves; ++k )
      load_curve( lk, static_cast<unsigned>(k), read_points( prhs[k], k+1, opt ) );

    std::size_t const n = static_cast<std::size_t>(ncurves);
    std::vector<double> W( n ), E( n );
    for ( unsigned i = 0; i < n; ++i ) W[i] = lk.writhe( i, E[i] );

    // n x 1 column vectors
    plhs[0] = mxCreateDoubleMatrix( n, 1, mxREAL );
    std::copy( W.begin(), W.end(), mxGetDoubles( plhs[0] ) );
    if ( nlhs > 1 ) {
      plhs[1] = mxCreateDoubleMatrix( n, 1, mxREAL );
      std::copy( E.begin(), E.end(), mxGetDoubles( plhs[1] ) );
    }
  } );
}
