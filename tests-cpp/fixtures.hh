// Analytic test curves and an independent (non certified) Gauss-integral
// reference, shared by the unit tests.  Coordinates are computed in long double
// and rounded to T, so the same curve is available in all precisions.
#pragma once

#include "linking_number.hh"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace fx {

  template <typename T> using Vec3 = LK::Vec3<T>;
  template <typename T> using Poly = std::vector<Vec3<T>>;
  using LD = long double;

  enum class Plane { XY, XZ, YZ };

  constexpr LD pi = std::numbers::pi_v<LD>;

  // regular n-gon inscribed in a circle of radius r centred at (cx,cy,cz)
  template <typename T>
  Poly<T>
  ring( LD cx, LD cy, LD cz, LD r, Plane pl, int n ) {
    Poly<T> v;
    v.reserve( std::size_t(n) );
    for ( int i = 0; i < n; ++i ) {
      LD const t = 2*pi*i/n, c = r*std::cos(t), s = r*std::sin(t);
      switch ( pl ) {
      case Plane::XY: v.push_back( { T(cx+c), T(cy+s), T(cz)   } ); break;
      case Plane::XZ: v.push_back( { T(cx+c), T(cy),   T(cz+s) } ); break;
      case Plane::YZ: v.push_back( { T(cx),   T(cy+c), T(cz+s) } ); break;
      }
    }
    return v;
  }

  // (p,q) torus curve on the torus of axis z, core radius R, tube radius r:
  // p turns around the z axis, q turns around the core circle.
  // Two curves with phases differing by pi/p are disjoint.
  template <typename T>
  Poly<T>
  torus_curve( int p, int q, LD phase, int n, LD R = 3, LD r = 1 ) {
    Poly<T> v;
    v.reserve( std::size_t(n) );
    for ( int i = 0; i < n; ++i ) {
      LD const th = 2*pi*i/n, a = q*th+phase, rho = R + r*std::cos(a);
      v.push_back( { T(rho*std::cos(p*th)), T(rho*std::sin(p*th)), T(r*std::sin(a)) } );
    }
    return v;
  }

  // number of vertices giving a faithful polygon for a (p,q) torus curve
  inline int torus_n( int p, int q ) { return 40 * std::max(std::abs(p),std::abs(q)) * std::max(1,std::abs(p)) + 20; }

  // ---- rigid / similarity transformations ------------------------------------
  template <typename T>
  Poly<T>
  translated( Poly<T> const & a, LD dx, LD dy, LD dz ) {
    Poly<T> v( a );
    for ( auto & p : v ) { p[0] = T(LD(p[0])+dx); p[1] = T(LD(p[1])+dy); p[2] = T(LD(p[2])+dz); }
    return v;
  }

  template <typename T>
  Poly<T>
  scaled( Poly<T> const & a, LD s ) {
    Poly<T> v( a );
    for ( auto & p : v ) for ( auto & c : p ) c = T(LD(c)*s);
    return v;
  }

  template <typename T>
  Poly<T>
  mirrored_z( Poly<T> const & a ) {
    Poly<T> v( a );
    for ( auto & p : v ) p[2] = -p[2];
    return v;
  }

  template <typename T>
  Poly<T>
  reversed( Poly<T> const & a ) {
    return Poly<T>( a.rbegin(), a.rend() );
  }

  // cyclic shift of the starting vertex
  template <typename T>
  Poly<T>
  shifted( Poly<T> const & a, std::size_t k ) {
    Poly<T> v( a );
    std::rotate( v.begin(), v.begin()+std::ptrdiff_t(k%v.size()), v.end() );
    return v;
  }

  // rotation by `angle` around the axis (1,2,3)
  template <typename T>
  Poly<T>
  rotated( Poly<T> const & a, LD angle ) {
    LD const n = std::sqrt(LD(14)), ux = 1/n, uy = 2/n, uz = 3/n;
    LD const c = std::cos(angle), s = std::sin(angle), k = 1-c;
    LD const m[3][3] = {
      { c+ux*ux*k,    ux*uy*k-uz*s, ux*uz*k+uy*s },
      { uy*ux*k+uz*s, c+uy*uy*k,    uy*uz*k-ux*s },
      { uz*ux*k-uy*s, uz*uy*k+ux*s, c+uz*uz*k    }
    };
    Poly<T> v( a );
    for ( std::size_t i = 0; i < a.size(); ++i ) {
      LD const x = a[i][0], y = a[i][1], z = a[i][2];
      for ( int r = 0; r < 3; ++r ) v[i][std::size_t(r)] = T( m[r][0]*x + m[r][1]*y + m[r][2]*z );
    }
    return v;
  }

  // insert the midpoint of every edge (same geometric curve)
  template <typename T>
  Poly<T>
  refined( Poly<T> const & a ) {
    Poly<T> v;
    v.reserve( 2*a.size() );
    for ( std::size_t i = 0; i < a.size(); ++i ) {
      Vec3<T> const & p = a[i], & q = a[(i+1)%a.size()];
      v.push_back( p );
      v.push_back( { T((LD(p[0])+LD(q[0]))/2), T((LD(p[1])+LD(q[1]))/2), T((LD(p[2])+LD(q[2]))/2) } );
    }
    return v;
  }

  // ---- independent reference: Gauss linking integral ---------------------------
  // (1/4pi) int int (r1-r2).(dr1 x dr2)/|r1-r2|^3 over two straight segments,
  // composite 3 point Gauss-Legendre rule (nsub subintervals per segment).
  inline LD
  gauss_segments( std::array<LD,3> const & P1, std::array<LD,3> const & P2,
                  std::array<LD,3> const & Q1, std::array<LD,3> const & Q2, int nsub = 24 ) {
    static LD const nodes[3]   = { LD(0.5)-std::sqrt(LD(0.6))/2, LD(0.5), LD(0.5)+std::sqrt(LD(0.6))/2 };
    static LD const weights[3] = { LD(5)/18, LD(8)/18, LD(5)/18 };
    std::array<LD,3> d1, d2;
    for ( std::size_t k = 0; k < 3; ++k ) { d1[k] = P2[k]-P1[k]; d2[k] = Q2[k]-Q1[k]; }
    std::array<LD,3> c = { d1[1]*d2[2]-d1[2]*d2[1], d1[2]*d2[0]-d1[0]*d2[2], d1[0]*d2[1]-d1[1]*d2[0] };
    LD sum = 0;
    for ( int a = 0; a < nsub*3; ++a ) {
      LD const s  = ( a/3 + nodes[a%3] )/nsub, ws = weights[a%3]/nsub;
      for ( int b = 0; b < nsub*3; ++b ) {
        LD const t  = ( b/3 + nodes[b%3] )/nsub, wt = weights[b%3]/nsub;
        LD r[3];
        for ( std::size_t k = 0; k < 3; ++k ) r[k] = (P1[k]+s*d1[k]) - (Q1[k]+t*d2[k]);
        LD const rr = std::sqrt( r[0]*r[0]+r[1]*r[1]+r[2]*r[2] );
        sum += ws*wt*( r[0]*c[0]+r[1]*c[1]+r[2]*c[2] )/(rr*rr*rr);
      }
    }
    return sum/(4*pi);
  }

  // Gauss linking integral of two closed polygons, midpoint rule on every pair
  // of edges (approximate: good to a few 1e-3 for the well separated curves
  // used here, enough to identify the integer and its sign).
  template <typename T>
  LD
  gauss_polys( Poly<T> const & A, Poly<T> const & B ) {
    LD sum = 0;
    for ( std::size_t i = 0; i < A.size(); ++i ) {
      Vec3<T> const & a1 = A[i], & a2 = A[(i+1)%A.size()];
      LD d1[3], ma[3];
      for ( std::size_t k = 0; k < 3; ++k ) { d1[k] = LD(a2[k])-LD(a1[k]); ma[k] = (LD(a2[k])+LD(a1[k]))/2; }
      for ( std::size_t j = 0; j < B.size(); ++j ) {
        Vec3<T> const & b1 = B[j], & b2 = B[(j+1)%B.size()];
        LD d2[3], r[3];
        for ( std::size_t k = 0; k < 3; ++k ) { d2[k] = LD(b2[k])-LD(b1[k]); r[k] = ma[k]-(LD(b2[k])+LD(b1[k]))/2; }
        LD const c0 = d1[1]*d2[2]-d1[2]*d2[1], c1 = d1[2]*d2[0]-d1[0]*d2[2], c2 = d1[0]*d2[1]-d1[1]*d2[0];
        LD const rr = std::sqrt( r[0]*r[0]+r[1]*r[1]+r[2]*r[2] );
        sum += ( r[0]*c0+r[1]*c1+r[2]*c2 )/(rr*rr*rr);
      }
    }
    return sum/(4*pi);
  }

  // Gauss writhe integral of a closed polygon, midpoint rule on all pairs of
  // non adjacent edges (approximate; adjacent edges contribute exactly zero)
  template <typename T>
  LD
  gauss_writhe( Poly<T> const & A ) {
    std::size_t const n = A.size();
    LD sum = 0;
    for ( std::size_t i = 0; i < n; ++i ) {
      Vec3<T> const & a1 = A[i], & a2 = A[(i+1)%n];
      LD d1[3], ma[3];
      for ( std::size_t k = 0; k < 3; ++k ) { d1[k] = LD(a2[k])-LD(a1[k]); ma[k] = (LD(a2[k])+LD(a1[k]))/2; }
      for ( std::size_t j = 0; j < n; ++j ) {
        std::size_t const dj = j > i ? j-i : i-j;
        if ( dj <= 1 || dj >= n-1 ) continue;
        Vec3<T> const & b1 = A[j], & b2 = A[(j+1)%n];
        LD d2[3], r[3];
        for ( std::size_t k = 0; k < 3; ++k ) { d2[k] = LD(b2[k])-LD(b1[k]); r[k] = ma[k]-(LD(b2[k])+LD(b1[k]))/2; }
        LD const c0 = d1[1]*d2[2]-d1[2]*d2[1], c1 = d1[2]*d2[0]-d1[0]*d2[2], c2 = d1[0]*d2[1]-d1[1]*d2[0];
        LD const rr = std::sqrt( r[0]*r[0]+r[1]*r[1]+r[2]*r[2] );
        sum += ( r[0]*c0+r[1]*c1+r[2]*c2 )/(rr*rr*rr);
      }
    }
    return sum/(4*pi);
  }

  // load a polygon into a LinkingNumber object
  template <typename L, typename T>
  void
  load( L & lk, unsigned i, Poly<T> const & p ) {
    lk.add_curve( i, std::span<Vec3<T> const>( p ) );
  }

}
