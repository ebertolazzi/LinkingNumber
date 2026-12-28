/****************************************************************************\
  Copyright (c) Enrico Bertolazzi 2018
  All Rights Reserved.

  This program is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.
  See the file license.txt for more details.
\****************************************************************************/

//
// Common helpers for the MEX interfaces `lk` and `writhe`.
//
// Conventions
//   * MEX files are compiled with the interleaved complex API (-R2018a)
//   * every C++ exception is caught inside `mexFunction` and converted
//     to a MATLAB error with identifier `LinkingNumber:<function>:<kind>`
//     *after* all C++ objects have been destroyed (mexErrMsgIdAndTxt does
//     not unwind the C++ stack)
//

#pragma once

#include "mex.h"
#include "linking_number.hh"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>

namespace LK::mex {

  //! Error with a MATLAB identifier suffix (`badInput`, `nargin`, ...)
  class MexError : public std::runtime_error {
    std::string kind_;
  public:
    MexError( std::string kind, std::string const & msg )
    : std::runtime_error( msg ), kind_( std::move(kind) ) {}
    [[nodiscard]] std::string const & kind() const noexcept { return kind_; }
  };

  //! Options accepted as trailing name/value pairs
  struct Options {
    bool drop_closing{true}; //!< drop last point if equal to the first one
  };

  //! Read-only view of an `n x 3` or `3 x n` real matrix as a list of points
  class PointsView {
    double const * data_{nullptr};
    std::size_t    n_{0};
    std::size_t    stride_point_{3};
    std::size_t    stride_coord_{1};
  public:
    PointsView() = default;
    PointsView( double const * d, std::size_t n, std::size_t sp, std::size_t sc )
    : data_(d), n_(n), stride_point_(sp), stride_coord_(sc) {}

    [[nodiscard]] std::size_t size() const noexcept { return n_; }
    [[nodiscard]] double operator () ( std::size_t k, std::size_t c ) const noexcept
    { return data_[k*stride_point_+c*stride_coord_]; }

    //! the last point coincides (bitwise) with the first one
    [[nodiscard]] bool
    closed() const noexcept {
      return n_ > 1 &&
             (*this)(0,0) == (*this)(n_-1,0) &&
             (*this)(0,1) == (*this)(n_-1,1) &&
             (*this)(0,2) == (*this)(n_-1,2);
    }
    void drop_last() noexcept { --n_; }
  };

  //! first/last indices (1-based) used in error messages
  inline std::string
  arg_name( int k ) { return "argument #" + std::to_string(k); }

  /*!
   | Validate `arg` and return a view of its points.
   |
   |  * real, non-sparse, non-complex `double` 2-D array
   |  * `3 x n` (points are the columns) or `n x 3` (points are the rows);
   |    a `3 x 3` matrix is read as `3 x n`: points are the columns
   |  * all entries finite, at least 3 distinct points
  \*/
  inline PointsView
  read_points( mxArray const * arg, int k, Options const & opt ) {
    std::string const who = arg_name(k);

    if ( !mxIsDouble(arg) || mxIsComplex(arg) || mxIsSparse(arg) )
      throw MexError( "badInput", who + " must be a real, full (non-sparse) matrix of class double" );
    if ( mxGetNumberOfDimensions(arg) != 2 )
      throw MexError( "badInput", who + " must be a 2-D matrix" );

    std::size_t const nr = mxGetM(arg);
    std::size_t const nc = mxGetN(arg);

    PointsView pts;
    double const * d = mxGetDoubles(arg);
    if ( nr == 3 )       pts = PointsView( d, nc, 3, 1  ); // 3 x n, columns are points
    else if ( nc == 3 )  pts = PointsView( d, nr, 1, nr ); // n x 3, rows are points
    else
      throw MexError(
        "badInput",
        who + " must be a 3 x n or n x 3 matrix, found " +
        std::to_string(nr) + " x " + std::to_string(nc)
      );

    std::size_t const total = nr*nc;
    for ( std::size_t i = 0; i < total; ++i )
      if ( !std::isfinite(d[i]) )
        throw MexError(
          "badInput", who + " contains NaN or Inf (linear index " + std::to_string(i+1) + ")"
        );

    if ( opt.drop_closing && pts.closed() ) pts.drop_last();

    if ( pts.size() < 3 )
      throw MexError(
        "badInput", who + " must contain at least 3 points" +
        (opt.drop_closing ? " (after dropping a duplicated closing point)" : "")
      );
    if ( pts.size() > std::numeric_limits<unsigned>::max() )
      throw MexError( "badInput", who + " has too many points" );

    return pts;
  }

  //! Copy `pts` in curve `ncurve` of `lk` and close it
  inline void
  load_curve( LinkingNumber<double> & lk, unsigned ncurve, PointsView const & pts ) {
    lk.reset( ncurve, static_cast<unsigned>(pts.size()) );
    for ( std::size_t i = 0; i < pts.size(); ++i )
      lk.add_point( ncurve, pts(i,0), pts(i,1), pts(i,2) );
    lk.close_curve( ncurve );
  }

  inline bool
  ieq( std::string const & a, char const * b ) {
    std::size_t i = 0;
    for ( ; i < a.size() && b[i] != '\0'; ++i )
      if ( std::tolower( static_cast<unsigned char>(a[i]) ) !=
           std::tolower( static_cast<unsigned char>(b[i]) ) ) return false;
    return i == a.size() && b[i] == '\0';
  }

  /*!
   | Split `prhs` in data arguments (all the leading non-text arguments)
   | and trailing `'Name',value` options.  Returns the number of data arguments.
  \*/
  inline int
  parse_options( int nrhs, mxArray const * prhs[], Options & opt ) {
    int ndata = 0;
    while ( ndata < nrhs && !mxIsChar(prhs[ndata]) ) ++ndata;
    if ( (nrhs-ndata) % 2 != 0 )
      throw MexError( "badOption", "options must be given as 'Name',value pairs" );
    for ( int k = ndata; k < nrhs; k += 2 ) {
      mxArray const * name  = prhs[k];
      mxArray const * value = prhs[k+1];
      if ( !mxIsChar(name) || mxGetNumberOfDimensions(name) != 2 || mxGetM(name) > 1 )
        throw MexError( "badOption", "option names must be text" );
      char * s = mxArrayToString( name );
      if ( s == nullptr ) throw MexError( "badOption", "invalid option name" );
      std::string const key( s );
      mxFree( s );
      bool const is_flag =
        mxGetNumberOfElements(value) == 1 && !mxIsComplex(value) && !mxIsSparse(value) &&
        (mxIsLogical(value) || mxIsDouble(value));
      if ( ieq( key, "DropClosing" ) ) {
        if ( !is_flag ) throw MexError( "badOption", "'DropClosing' must be a logical scalar" );
        opt.drop_closing = mxIsLogical(value) ? mxIsLogicalScalarTrue(value)
                                              : mxGetScalar(value) != 0;
      } else {
        throw MexError( "badOption", "unknown option '" + key + "'" );
      }
    }
    return ndata;
  }

  /*!
   | Run `body()` converting any exception into a MATLAB error
   | `LinkingNumber:<fname>:<kind>`.  The error is raised outside the
   | `try` block so that no C++ object is leaked.
  \*/
  template <typename F>
  void
  guarded( char const * fname, F && body ) {
    char id[96]   = "";
    char msg[2048] = "";
    bool failed = false;
    try {
      body();
    } catch ( MexError const & e ) {
      std::snprintf( id,  sizeof id,  "LinkingNumber:%s:%s", fname, e.kind().c_str() );
      std::snprintf( msg, sizeof msg, "%s", e.what() );
      failed = true;
    } catch ( LK::Error const & e ) {
      std::snprintf( id,  sizeof id,  "LinkingNumber:%s:computation", fname );
      std::snprintf( msg, sizeof msg, "%s", e.what() );
      failed = true;
    } catch ( std::bad_alloc const & ) {
      std::snprintf( id,  sizeof id,  "LinkingNumber:%s:outOfMemory", fname );
      std::snprintf( msg, sizeof msg, "out of memory" );
      failed = true;
    } catch ( std::exception const & e ) {
      std::snprintf( id,  sizeof id,  "LinkingNumber:%s:internal", fname );
      std::snprintf( msg, sizeof msg, "%s", e.what() );
      failed = true;
    } catch ( ... ) {
      std::snprintf( id,  sizeof id,  "LinkingNumber:%s:internal", fname );
      std::snprintf( msg, sizeof msg, "unknown C++ exception" );
      failed = true;
    }
    if ( failed ) mexErrMsgIdAndTxt( id, "%s", msg );
  }

}
