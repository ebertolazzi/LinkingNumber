// Minimal in-repo test framework for the CTest executables (no external dependency).
//
//   TEST_CASE(name) { ... }      register a test case (run by lktest::run_all)
//   TEST_CASE_FP(name) { ... }   same, instantiated for float, double, long double
//                                inside the body the type is `T`
//   CHECK(cond)                  boolean check
//   CHECK_EQ(a,b)                equality, prints both values on failure
//   CHECK_NEAR(a,b,tol)          |a-b| <= tol (NaN never passes), prints values
//   CHECK_THROWS(expr)           expr must throw LK::Error
//   CHECK_THROWS_WITH(expr,str)  ... and the message must contain `str`
//   CHECK_NOTHROW(expr)          expr must not throw
//
// A failed check is recorded and the test case continues; an exception that
// escapes a test case is a failure.  The process exit status is non zero when
// anything failed.  Old style executables use CHECK + lktest::finish().
#pragma once

#include <cmath>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

namespace lktest {

  inline int  & failures() { static int n = 0; return n; }
  inline long & checks()   { static long n = 0; return n; }
  inline char const * & current_case() { static char const * c = ""; return c; }

  inline void
  fail( std::string const & what, char const file[], int line ) {
    ++failures();
    std::cerr << file << ':' << line << ": [" << current_case() << "] " << what << '\n';
  }

  inline void
  report( bool ok, char const expr[], char const file[], int line ) {
    ++checks();
    if ( ok ) return;
    fail( std::string("CHECK failed: ") + expr, file, line );
  }

  // printable form: promotes char-like integers so they print as numbers
  template <typename A>
  auto show( A const & a ) {
    if constexpr ( std::is_arithmetic_v<A> ) return +a; else return a;
  }

  template <typename A, typename B>
  void
  report_eq( A const & a, B const & b, char const ea[], char const eb[], char const file[], int line ) {
    ++checks();
    if ( a == b ) return;
    std::ostringstream s;
    s << "CHECK_EQ failed: " << ea << " == " << eb << "  (" << show(a) << " vs " << show(b) << ")";
    fail( s.str(), file, line );
  }

  inline void
  report_near( long double a, long double b, long double tol,
               char const ea[], char const eb[], char const file[], int line ) {
    ++checks();
    long double const d = std::fabs( a-b );
    if ( d <= tol ) return;     // false for NaN
    std::ostringstream s;
    s.precision(18);
    s << "CHECK_NEAR failed: " << ea << " ~ " << eb << "  (" << a << " vs " << b
      << ", |diff| = " << d << " > tol = " << tol << ")";
    fail( s.str(), file, line );
  }

  inline void
  report_throw( bool thrown, bool right_msg, char const expr[], char const msg[],
                char const file[], int line ) {
    ++checks();
    if ( thrown && right_msg ) return;
    std::ostringstream s;
    if ( !thrown ) s << "expected LK::Error, nothing thrown: " << expr;
    else           s << "LK::Error message does not contain \"" << msg << "\": " << expr;
    fail( s.str(), file, line );
  }

  // ---- registry ------------------------------------------------------------
  struct Case { std::string name; void (*fn)(); };
  inline std::vector<Case> & registry() { static std::vector<Case> r; return r; }

  struct Registrar {
    Registrar( char const name[], void (*fn)() ) { registry().push_back( { name, fn } ); }
  };

  // Run every registered case (optional argv[1]: substring filter, "-l": list).
  inline int
  run_all( char const suite[], int argc = 0, char ** argv = nullptr ) {
    std::string_view filter;
    bool list = false;
    if ( argc > 1 ) { filter = argv[1]; if ( filter == "-l" ) { list = true; filter = {}; } }
    int ncase = 0, nbad = 0;
    for ( auto const & c : registry() ) {
      if ( !filter.empty() && c.name.find(filter) == std::string::npos ) continue;
      if ( list ) { std::cout << c.name << '\n'; continue; }
      ++ncase;
      current_case() = c.name.c_str();
      int const before = failures();
      try { c.fn(); }
      catch ( std::exception const & e ) { fail( std::string("unexpected exception: ") + e.what(), "?", 0 ); }
      catch ( ... )                      { fail( "unexpected non-standard exception", "?", 0 ); }
      if ( failures() != before ) ++nbad;
    }
    if ( list ) return EXIT_SUCCESS;
    std::cout << suite << ": " << ncase << " test case(s), " << checks() << " check(s), "
              << failures() << " failure(s)\n";
    if ( failures() == 0 ) return EXIT_SUCCESS;
    std::cerr << suite << ": " << nbad << " test case(s) FAILED\n";
    return EXIT_FAILURE;
  }

  inline int
  finish( char const name[] ) {
    if ( failures() == 0 ) { std::cout << name << ": all checks passed (" << checks() << ")\n"; return EXIT_SUCCESS; }
    std::cerr << name << ": " << failures() << " check(s) FAILED\n";
    return EXIT_FAILURE;
  }

  // Deterministic, platform independent perturbation (replaces rand())
  class Lcg {
    unsigned long long state_;
  public:
    explicit Lcg( unsigned long long seed = 12345 ) : state_(seed) {}
    // uniform integer in [0,n)
    unsigned next( unsigned n ) {
      state_ = state_*6364136223846793005ULL + 1442695040888963407ULL;
      return static_cast<unsigned>( (state_>>33) % n );
    }
    // uniform real in [lo,hi)
    double uniform( double lo, double hi ) { return lo + (hi-lo)*next(1u<<30)/double(1u<<30); }
  };

}

#define CHECK(COND)        ::lktest::report( bool(COND), #COND, __FILE__, __LINE__ )
#define CHECK_EQ(A,B)      ::lktest::report_eq( (A), (B), #A, #B, __FILE__, __LINE__ )
#define CHECK_NEAR(A,B,TOL) \
  ::lktest::report_near( static_cast<long double>(A), static_cast<long double>(B), \
                         static_cast<long double>(TOL), #A, #B, __FILE__, __LINE__ )
#define CHECK_THROWS_WITH(EXPR,MSG) \
  do { bool lk_thrown_ = false, lk_msg_ = false; \
       try { (void)(EXPR); } \
       catch ( ::LK::Error const & lk_e_ ) { lk_thrown_ = true; \
         lk_msg_ = std::string_view(lk_e_.what()).find(MSG) != std::string_view::npos; } \
       ::lktest::report_throw( lk_thrown_, lk_msg_, #EXPR, MSG, __FILE__, __LINE__ ); } while ( false )
#define CHECK_THROWS(EXPR) CHECK_THROWS_WITH( EXPR, "" )
#define CHECK_NOTHROW(EXPR) \
  do { bool lk_ok_ = true; std::string lk_what_; \
       try { (void)(EXPR); } catch ( std::exception const & lk_e_ ) { lk_ok_ = false; lk_what_ = lk_e_.what(); } \
       ::lktest::report( lk_ok_, ( "no exception: " #EXPR " (threw: " + lk_what_ + ")" ).c_str(), __FILE__, __LINE__ ); \
     } while ( false )

#define LKT_CAT_(A,B) A##B
#define LKT_CAT(A,B)  LKT_CAT_(A,B)

#define TEST_CASE(NAME) \
  static void NAME(); \
  static ::lktest::Registrar LKT_CAT(lkt_reg_,NAME)( #NAME, &NAME ); \
  static void NAME()

#define TEST_CASE_FP(NAME) \
  template <typename T> static void LKT_CAT(NAME,_impl)(); \
  static ::lktest::Registrar LKT_CAT(lkt_regf_,NAME)( #NAME "<float>",       &LKT_CAT(NAME,_impl)<float> ); \
  static ::lktest::Registrar LKT_CAT(lkt_regd_,NAME)( #NAME "<double>",      &LKT_CAT(NAME,_impl)<double> ); \
  static ::lktest::Registrar LKT_CAT(lkt_regl_,NAME)( #NAME "<long double>", &LKT_CAT(NAME,_impl)<long double> ); \
  template <typename T> static void LKT_CAT(NAME,_impl)()

#define LKT_MAIN(SUITE) \
  int main( int argc, char ** argv ) { return ::lktest::run_all( SUITE, argc, argv ); }
