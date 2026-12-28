// lk_bench: certified linking numbers (library LK::LinkingNumber) of the
// candidate pairs of a collection of closed polylines stored in a PL type
// BCC file (Cem Yuksel's Binary Curve Collection format, as used by
// Qu & James, "Fast Linking Numbers", ACM TOG 40(4), 2021).
//
// Usage:
//   lk_bench in_pl.bcc [--pairs pairs.txt] [--out cert.txt] [--compare ref.txt]
//                      [--threads N] [--mode auto|pairs|mt] [--quiet] [--search-only]
//
//   --pairs    "i,j" per line (0-based).  Without it the candidate pairs are
//              found with an axis sweep on the curve bounding boxes (closed
//              boxes, so touching boxes are candidates, as in their code).
//   --out      certificate in their format: first line = number of curves, then
//              "i,j,lk" for lk != 0, 0-based, i<j, sorted by (i,j).
//   --compare  certificate to compare with; the exit status is 3 on mismatch.
//   --search-only  only the candidate search (prints its time and pair count)
//   --mode     pairs: one single thread evaluate() per pair, pairs spread over
//                     the threads;
//              mt:    pairs one after the other, eval_mt() on each;
//              auto:  mt if there are fewer pairs than threads, else pairs.
//
// Timing (std::chrono::steady_clock, wall clock) excludes file loading and the
// loading of the curves in the library; it is split in candidate search and
// evaluation.  A pair is "not certified" if the library throws or the
// error bound `fraction` is >= 1/2; such pairs are reported on stderr, the
// exit status is then 4.  Exit status: 0 ok, 1 error, 2 usage, 3 mismatch, 4 not
// certified.  The last line of stdout is machine readable (LKBENCH ...).

#include "linking_number.hh"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <fstream>
#include <iostream>
#include <map>
#include <mutex>
#include <numeric>
#include <span>
#include <sstream>
#include <string>
#include <thread>
#include <utility>
#include <vector>

namespace {

  using clk   = std::chrono::steady_clock;
  using P3    = LK::Vec3<double>;
  using Pair  = std::pair<unsigned,unsigned>;
  using Cert  = std::map<Pair,int>;

  double ms( clk::time_point a, clk::time_point b ) {
    return std::chrono::duration<double,std::milli>( b - a ).count();
  }

  struct Fail : std::runtime_error { using std::runtime_error::runtime_error; };

  // ---------------------------------------------------------------- BCC ---
  struct Curves {
    std::vector<P3>          pts;
    std::vector<std::size_t> off{0}; // curve k is pts[off[k]..off[k+1])
    std::size_t ncurves() const { return off.size()-1; }
    std::size_t npoints( std::size_t k ) const { return off[k+1]-off[k]; }
  };

  // Header (64 bytes): "BCC", byteCount (0x44 = int32+float32), curve type
  // ("PL"), dimensions (3), up dimension, uint64 curveCount, uint64 total
  // control points, 40 bytes of file info.  Then for each curve an int32
  // control point count (negative = looped/closed) and 3*count float32.
  Curves read_bcc( std::string const & fname ) {
    std::ifstream f( fname, std::ios::binary );
    if ( !f ) throw Fail( "cannot open " + fname );
    std::vector<char> buf( (std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>() );
    if ( buf.size() < 64 ) throw Fail( "incomplete BCC header: " + fname );
    char const * h = buf.data();
    if ( h[0] != 'B' || h[1] != 'C' || h[2] != 'C' ) throw Fail( "not a BCC file: " + fname );
    if ( static_cast<unsigned char>(h[3]) != 0x44 ) throw Fail( "BCC: only int32/float32 supported" );
    if ( h[4] != 'P' || h[5] != 'L' ) throw Fail( "BCC: curve type is not PL (use fln_discretize first)" );
    if ( h[6] != 3 ) throw Fail( "BCC: only 3D data supported" );
    std::uint64_t ncurves, total;
    std::memcpy( &ncurves, h+8,  8 );
    std::memcpy( &total,   h+16, 8 );
    Curves C;
    C.off.reserve( ncurves+1 );
    C.pts.reserve( total );
    std::size_t pos = 64;
    for ( std::uint64_t k = 0; k < ncurves; ++k ) {
      if ( pos + 4 > buf.size() ) throw Fail( "BCC: truncated file (curve header)" );
      std::int32_t cnt;
      std::memcpy( &cnt, buf.data()+pos, 4 );
      pos += 4;
      bool const looped = cnt < 0;
      std::size_t const n = static_cast<std::size_t>( looped ? -static_cast<std::int64_t>(cnt) : cnt );
      if ( !looped && n > 0 )
        throw Fail( "BCC: curve " + std::to_string(k) + " is open (positive point count)" );
      if ( pos + 12*n > buf.size() ) throw Fail( "BCC: truncated file (points)" );
      for ( std::size_t i = 0; i < n; ++i ) {
        float v[3];
        std::memcpy( v, buf.data()+pos+12*i, 12 );
        C.pts.push_back( { double(v[0]), double(v[1]), double(v[2]) } );
      }
      pos += 12*n;
      C.off.push_back( C.pts.size() );
    }
    return C;
  }

  // ------------------------------------------------------------ pairs I/O --
  std::vector<Pair> read_pairs( std::string const & fname, std::size_t ncurves ) {
    std::ifstream f( fname );
    if ( !f ) throw Fail( "cannot open " + fname );
    std::vector<Pair> v;
    std::string line;
    while ( std::getline( f, line ) ) {
      if ( line.empty() ) continue;
      char * e1 = nullptr;
      long long const a = std::strtoll( line.c_str(), &e1, 10 );
      if ( *e1 != ',' ) throw Fail( "bad pair line: " + line );
      long long const b = std::strtoll( e1+1, nullptr, 10 );
      if ( a < 0 || b < 0 || std::size_t(a) >= ncurves || std::size_t(b) >= ncurves || a == b )
        throw Fail( "pair out of range: " + line );
      v.emplace_back( unsigned(std::min(a,b)), unsigned(std::max(a,b)) );
    }
    std::sort( v.begin(), v.end() );
    v.erase( std::unique( v.begin(), v.end() ), v.end() );
    return v;
  }

  // -------------------------------------------------- candidate search -----
  // Closed axis aligned boxes, sweep along the axis with the smallest expected
  // overlap (largest ratio between global range and mean width).
  std::vector<Pair> candidate_pairs( Curves const & C ) {
    std::size_t const n = C.ncurves();
    std::vector<std::array<double,3>> lo( n ), hi( n );
    std::vector<unsigned> ids;
    ids.reserve( n );
    for ( std::size_t k = 0; k < n; ++k ) {
      if ( C.npoints(k) == 0 ) continue;
      auto l = C.pts[C.off[k]], h = l;
      for ( std::size_t i = C.off[k]+1; i < C.off[k+1]; ++i )
        for ( int d = 0; d < 3; ++d ) {
          l[std::size_t(d)] = std::min( l[std::size_t(d)], C.pts[i][std::size_t(d)] );
          h[std::size_t(d)] = std::max( h[std::size_t(d)], C.pts[i][std::size_t(d)] );
        }
      lo[k] = l; hi[k] = h;
      ids.push_back( unsigned(k) );
    }
    std::vector<Pair> out;
    if ( ids.size() < 2 ) return out;
    std::size_t axis = 0;
    double best = -1;
    for ( std::size_t d = 0; d < 3; ++d ) {
      double mn = INFINITY, mx = -INFINITY, w = 0;
      for ( unsigned k : ids ) { mn = std::min(mn,lo[k][d]); mx = std::max(mx,hi[k][d]); w += hi[k][d]-lo[k][d]; }
      double const ratio = (mx-mn) / (w/double(ids.size()) + 1e-300);
      if ( ratio > best ) { best = ratio; axis = d; }
    }
    std::sort( ids.begin(), ids.end(), [&]( unsigned a, unsigned b ) { return lo[a][axis] < lo[b][axis]; } );
    std::size_t const a1 = (axis+1)%3, a2 = (axis+2)%3;
    for ( std::size_t a = 0; a < ids.size(); ++a ) {
      unsigned const i = ids[a];
      for ( std::size_t b = a+1; b < ids.size() && lo[ids[b]][axis] <= hi[i][axis]; ++b ) {
        unsigned const j = ids[b];
        if ( lo[j][a1] <= hi[i][a1] && lo[i][a1] <= hi[j][a1] &&
             lo[j][a2] <= hi[i][a2] && lo[i][a2] <= hi[j][a2] )
          out.emplace_back( std::min(i,j), std::max(i,j) );
      }
    }
    std::sort( out.begin(), out.end() );
    return out;
  }

  // ------------------------------------------------------- certificates ----
  Cert read_cert( std::string const & fname, std::size_t & n ) {
    std::ifstream f( fname );
    if ( !f ) throw Fail( "cannot open " + fname );
    std::string line;
    if ( !std::getline( f, line ) ) throw Fail( "empty certificate " + fname );
    n = std::size_t( std::strtoull( line.c_str(), nullptr, 10 ) );
    Cert c;
    while ( std::getline( f, line ) ) {
      if ( line.empty() ) continue;
      char * e1 = nullptr; char * e2 = nullptr;
      long long const a = std::strtoll( line.c_str(), &e1, 10 );
      if ( *e1 != ',' ) throw Fail( "bad certificate line: " + line );
      long long const b = std::strtoll( e1+1, &e2, 10 );
      if ( *e2 != ',' ) throw Fail( "bad certificate line: " + line );
      long long const v = std::strtoll( e2+1, nullptr, 10 );
      if ( v != 0 ) c[ { unsigned(std::min(a,b)), unsigned(std::max(a,b)) } ] = int(v);
    }
    return c;
  }

} // namespace

int main( int argc, char ** argv ) {
  std::string in, pairs_file, out_file, cmp_file, mode = "auto";
  unsigned nthreads = 0;
  bool quiet = false, search_only = false;
  for ( int a = 1; a < argc; ++a ) {
    std::string const s = argv[a];
    auto next = [&]() -> std::string {
      if ( a+1 >= argc ) { std::cerr << "missing value for " << s << "\n"; std::exit(2); }
      return argv[++a];
    };
    if      ( s == "--pairs"   ) pairs_file = next();
    else if ( s == "--out"     ) out_file   = next();
    else if ( s == "--compare" ) cmp_file   = next();
    else if ( s == "--mode"    ) mode       = next();
    else if ( s == "--threads" ) nthreads   = unsigned(std::strtoul( next().c_str(), nullptr, 10 ));
    else if ( s == "--quiet"   ) quiet      = true;
    else if ( s == "--search-only" ) search_only = true;
    else if ( !s.empty() && s[0] == '-' ) { std::cerr << "unknown option " << s << "\n"; return 2; }
    else if ( in.empty() ) in = s;
    else { std::cerr << "too many arguments\n"; return 2; }
  }
  if ( in.empty() || (mode != "auto" && mode != "pairs" && mode != "mt") ) {
    std::cerr << "usage: " << argv[0]
              << " in_pl.bcc [--pairs f] [--out f] [--compare f] [--threads N] [--mode auto|pairs|mt] [--quiet] [--search-only]\n";
    return 2;
  }

  try {
    // ---- load (not timed)
    auto const tl0 = clk::now();
    Curves const C = read_bcc( in );
    std::size_t const ncurves = C.ncurves();
    std::vector<Pair> pairs;
    bool const have_pairs = !pairs_file.empty();
    if ( have_pairs ) pairs = read_pairs( pairs_file, ncurves );
    LK::LinkingNumber<double> lk{ static_cast<unsigned>(ncurves) };
    if ( nthreads > 0 ) lk.set_num_threads( nthreads );
    nthreads = lk.num_threads();
    std::size_t segments = 0;
    for ( std::size_t k = 0; k < ncurves; ++k ) {
      if ( C.npoints(k) == 0 ) continue;
      lk.add_curve( unsigned(k), std::span<P3 const>( C.pts.data()+C.off[k], C.npoints(k) ) );
      segments += C.npoints(k);
    }
    auto const tl1 = clk::now();

    // ---- candidate search
    auto const tc0 = clk::now();
    if ( !have_pairs ) pairs = candidate_pairs( C );
    auto const tc1 = clk::now();

    if ( search_only ) {
      std::printf( "LKBENCH curves=%zu pairs=%zu t_cand_ms=%.3f\n", ncurves, pairs.size(), ms( tc0, tc1 ) );
      return 0;
    }

    // ---- evaluation
    std::size_t const np = pairs.size();
    std::vector<int>           lkv( np, 0 );
    std::vector<double>        frac( np, 0 );
    std::vector<unsigned char> st( np, 0 ); // 0 ok, 1 not certified, 2 error
    std::mutex                 mtx;
    std::vector<std::string>   msgs;
    auto note = [&]( std::size_t k, std::string const & what ) {
      std::lock_guard<std::mutex> g( mtx );
      if ( msgs.size() < 50 ) {
        std::ostringstream o;
        o << "pair " << pairs[k].first << ',' << pairs[k].second << ": " << what;
        msgs.push_back( o.str() );
      }
    };
    bool const use_mt = mode == "mt" || (mode == "auto" && np < nthreads);
    auto const te0 = clk::now();
    if ( use_mt ) {
      for ( std::size_t k = 0; k < np; ++k ) {
        try {
          lkv[k] = lk.eval_mt( pairs[k].first, pairs[k].second );
        } catch ( std::exception const & e ) {
          st[k] = 2; note( k, e.what() );
        }
      }
    } else {
      std::atomic<std::size_t> next{0};
      std::size_t const chunk = std::clamp<std::size_t>( np / (std::size_t(nthreads)*64), 1, 64 );
      auto work = [&]() {
        for (;;) {
          std::size_t const k0 = next.fetch_add( chunk );
          if ( k0 >= np ) break;
          std::size_t const k1 = std::min( np, k0+chunk );
          for ( std::size_t k = k0; k < k1; ++k ) {
            try {
              int v = 0; double fr = 0;
              lk.evaluate( pairs[k].first, pairs[k].second, v, fr );
              lkv[k] = v; frac[k] = fr;
              if ( !(std::abs(fr) < 0.5) ) { st[k] = 1; note( k, "not certified, fraction = " + std::to_string(fr) ); }
            } catch ( std::exception const & e ) {
              st[k] = 2; note( k, e.what() );
            }
          }
        }
      };
      unsigned const nw = unsigned(std::min<std::size_t>( nthreads, std::max<std::size_t>( np, 1 ) ));
      std::vector<std::thread> th;
      for ( unsigned t = 1; t < nw; ++t ) th.emplace_back( work );
      work();
      for ( auto & t : th ) t.join();
    }
    auto const te1 = clk::now();

    std::size_t nbad = 0, nnonzero = 0;
    double maxfrac = 0;
    for ( std::size_t k = 0; k < np; ++k ) {
      if ( st[k] != 0 ) ++nbad;
      else if ( lkv[k] != 0 ) ++nnonzero;
      maxfrac = std::max( maxfrac, frac[k] );
    }
    for ( auto const & m : msgs ) std::cerr << "NOT CERTIFIED " << m << "\n";
    if ( nbad > msgs.size() ) std::cerr << "... " << nbad-msgs.size() << " more\n";

    // ---- certificate
    Cert mine;
    for ( std::size_t k = 0; k < np; ++k )
      if ( st[k] == 0 && lkv[k] != 0 ) mine[pairs[k]] = lkv[k];
    if ( !out_file.empty() ) {
      std::ofstream o( out_file );
      if ( !o ) throw Fail( "cannot write " + out_file );
      o << ncurves << '\n';
      for ( auto const & [p,v] : mine ) o << p.first << ',' << p.second << ',' << v << '\n';
    }

    double const t_cand = ms( tc0, tc1 ), t_eval = ms( te0, te1 );
    int status = nbad > 0 ? 4 : 0;
    char cmpbuf[128] = "";
    if ( !cmp_file.empty() ) {
      std::size_t nref = 0;
      Cert const ref = read_cert( cmp_file, nref );
      std::size_t match = 0, differ = 0, missing = 0, extra = 0;
      for ( auto const & [p,v] : ref ) {
        auto it = mine.find( p );
        if      ( it == mine.end() ) ++missing;
        else if ( it->second == v )  ++match;
        else                         ++differ;
      }
      for ( auto const & [p,v] : mine ) if ( !ref.contains( p ) ) ++extra;
      bool const same = differ == 0 && missing == 0 && extra == 0 && nref == ncurves;
      if ( nref != ncurves ) std::cerr << "COMPARE: curve count " << ncurves << " vs reference " << nref << "\n";
      std::snprintf( cmpbuf, sizeof cmpbuf, " match_ref=%d ref_nonzero=%zu ref_match=%zu ref_differ=%zu ref_missing=%zu ref_extra=%zu",
                     same ? 1 : 0, ref.size(), match, differ, missing, extra );
      if ( !quiet )
        std::cout << "compare: " << match << " match, " << differ << " differ, " << missing
                  << " missing, " << extra << " extra (nonzero entries; reference has " << ref.size() << ")\n";
      if ( !same && status == 0 ) status = 3;
    }

    if ( !quiet ) {
      std::cout << "curves=" << ncurves << " segments=" << segments << " pairs=" << np
                << (have_pairs ? " (from file)" : " (own AABB search)")
                << " nonzero=" << nnonzero << " threads=" << nthreads
                << " mode=" << (use_mt ? "mt" : "pairs") << "\n"
                << "load (excluded)     " << ms( tl0, tl1 ) << " ms\n"
                << "candidate search    " << t_cand << " ms\n"
                << "LK evaluation       " << t_eval << " ms\n"
                << "total               " << t_cand + t_eval << " ms\n"
                << "not certified/err   " << nbad << ", max error fraction " << maxfrac << "\n";
    }
    std::printf( "LKBENCH curves=%zu segments=%zu pairs=%zu nonzero=%zu threads=%u mode=%s "
                 "t_cand_ms=%.3f t_eval_ms=%.3f t_total_ms=%.3f noncert=%zu max_fraction=%.3g%s\n",
                 ncurves, segments, np, nnonzero, nthreads, use_mt ? "mt" : "pairs",
                 t_cand, t_eval, t_cand+t_eval, nbad, maxfrac, cmpbuf );
    return status;
  } catch ( std::exception const & e ) {
    std::cerr << "lk_bench: " << e.what() << "\n";
    return 1;
  }
}
