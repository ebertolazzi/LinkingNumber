<p align="center">
  <img src="icon.png" alt="LinkingNumber" width="200">
</p>

<h1 align="center">LinkingNumber</h1>

<p align="center">
  <b>Certified computation of the linking number and of the writhe of closed polygonal curves</b><br>
  a C++20 library with a MATLAB interface
</p>

<p align="center">
  <a href="https://ebertolazzi.github.io/LinkingNumber/"><img src="https://img.shields.io/badge/docs-online-0a7c86" alt="Documentation"></a>
  <a href="https://arxiv.org/abs/1912.13121"><img src="https://img.shields.io/badge/arXiv-1912.13121-b31b1b" alt="arXiv"></a>
  <img src="https://img.shields.io/badge/C%2B%2B-20-1f3a93" alt="C++20">
  <img src="https://img.shields.io/badge/MATLAB-R2018a%2B-e16737" alt="MATLAB">
</p>

---

Features
--------

- **Certified result**: every linking number comes with a rigorous floating point
  error bound; the integer is returned only when the bound guarantees it
  (algorithm of Bertolazzi, Ghiloni and Specogna, [arXiv:1912.13121](https://arxiv.org/abs/1912.13121)).
- **Exact on polygonal curves**: no quadrature, the Gauss integral is evaluated
  in closed form segment by segment as a sum of solid angles.
- **Writhe** of a closed polygon or a union of disjoint closed polygons, with an absolute error bound.
- **Fast**: multithreaded evaluation (`eval_mt`, `writhe_mt`, `evals`).
- **Modern C++20**: header + one source file, concepts for point types and
  ranges, `float` / `double` / `long double`, exceptions of type `LK::Error`.
- **MATLAB** MEX functions `lk` and `writhe` with full input validation.
- CMake package `LinkingNumber::linking_number`, Rake tasks, online docs.

Quick start
-----------

```sh
rake            # configure and build (Release)
rake test       # C++ tests
rake mex        # MATLAB MEX files in toolbox/bin
```

```cpp
#include "linking_number.hh"
#include <cmath>
#include <numbers>
#include <vector>

int main() {
  std::vector<LK::Vec3<double>> a, b;
  for ( int k = 0; k < 100; ++k ) {
    double t = 2 * std::numbers::pi * k / 100;
    a.push_back( { std::cos(t), std::sin(t), 0 } );     // circle in the xy plane
    b.push_back( { 1 + std::cos(t), 0, std::sin(t) } ); // circle in the xz plane
  }
  LK::LinkingNumber<double> lk( 2 );
  lk.add_curve( 0, a );
  lk.add_curve( 1, b );
  int L = lk.eval( 0, 1 ); // -1 (Hopf link), certified
}
```

```matlab
t = linspace(0,2*pi,101); t(end) = [];
P = [cos(t); sin(t); 0*t];
Q = [1+cos(t); 0*t; sin(t)];
[L,err] = lk(P,Q)   % L(1,2) = -1, abs(err(1,2)) < 0.5 means certified
```

Mathematical background
-----------------------

Given two closed curves $\mathbf{p}:[0,N]\to\mathbb{R}^3$ and
$\mathbf{q}:[0,M]\to\mathbb{R}^3$, with $\mathbf{p}(0)=\mathbf{p}(N)$ and
$\mathbf{q}(0)=\mathbf{q}(M)$, their linking number is the Gauss double integral

$$
  L(\mathbf{p},\mathbf{q}) = \frac{1}{4\pi}
  \int_{0}^{N}\int_{0}^{M}
  \frac{\bigl(\mathbf{q}(s)-\mathbf{p}(t)\bigr)\cdot\bigl(\mathbf{q}'(s)\times\mathbf{p}'(t)\bigr)}
       {\lVert\mathbf{q}(s)-\mathbf{p}(t)\rVert^{3}}
  \,\mathrm{d}s\,\mathrm{d}t ,
$$

which is an integer whenever the two curves do not intersect.
The library handles piecewise linear curves given by their vertices

$$
  \{\mathbf{p}_0,\mathbf{p}_1,\ldots,\mathbf{p}_N\}
  \qquad
  \{\mathbf{q}_0,\mathbf{q}_1,\ldots,\mathbf{q}_M\}.
$$

The paper describing the method, with the full error analysis, is in
[`doc_latex/`](doc_latex) (`rake paper`).

C++ interface
-------------

The library needs a C++20 compiler (Clang 15+, GCC 11+, MSVC 2019 16.11+) and
lives in the namespace `LK`.  Load it with

```cpp
#include "linking_number.hh"
```

Instantiate the linking number manager (`float`, `double` and `long double`
are supported):

```cpp
unsigned max_curve_stored = 2;
LK::LinkingNumber<double> lk(max_curve_stored);
```

the class ``lk`` can store more than two curves.
Now insert the curves by points, incrementally

```cpp
unsigned ncurve=0;
lk.reset( ncurve ); // initialize curve

lk.add_point( ncurve, x0, y0, z0 );
lk.add_point( ncurve, x1, y1, z1 );

// ...

lk.add_point( ncurve, xn, yn, zn );
lk.close_curve( ncurve ); // the last point is joined to the first one
```

and compute the linking number

```cpp
int lknumber = lk.eval( 0, 1 ); // throws LK::Error if the result cannot be certified
```

A curve can be inserted by passing all the points of a range
(`std::vector`, `std::span`, any `std::ranges::input_range`)

```cpp
std::vector<Tvec> pnts;

// ... fill the vector

lk.add_curve( ncurve, pnts );
```

where ``Tvec`` is any structure or class with the members ``x``, ``y`` and ``z``
(concept `LK::PointLike`), or `LK::Vec3<double>` = `std::array<double,3>`.
Another possibility is to use a ``n x 3`` C array

```cpp
double curve[npts][3];

// fill the points

lk.add_curve( ncurve, curve, npts );
```

The linking number of two curves can be computed in one shot

```cpp
int lknumber = lk.eval( a, b );                       // two point ranges
int lknumber = lk.eval( curve1, n1, curve2, n2 );     // two n x 3 arrays
int lknumber = lk.eval_mt( 0, 1 );                    // multi-threaded
```

The function `evaluate` returns the linking number and an upper bound on the
angular error in turns. Supply disjoint closed polygons or closed integer
chains. The residual check can detect some invalid inputs, but cannot prove
closure or disjointness. A successful call has `fraction < 0.5`.

```cpp
int lk_value; double fraction;
lk.evaluate( 0, 1, lk_value, fraction );
double err;
double w = lk.writhe( 0, err );     // or lk.writhe_mt( 0, err )
```

The public linking result and segment weights remain `int`. Internally,
`BigAngle::getSigma()` returns a checked `std::int64_t` turn count. A linking
number outside the public range raises `LK::Error`. Rebuild client code that
uses `BigAngle` because its layout has changed. Binary doubling applies a
weight in logarithmic time, including the most negative `int`. The bound
still accounts for the multiplicity of each error.

For a union of disjoint closed polygons, use `add_segment` to put their edges
in one slot. Writhe uses one evaluation per unordered nonincident pair and
identifies common vertices by exact coordinate equality. There is no need to
insert zero-weight separators. Linking rejects shared endpoints across slots.

Having loaded ``m`` curves it is possible to compute directly a matrix of
linking numbers (computed in parallel) where ``Mij`` is the linking number of
the i-th curve vs j-th curve.
For example

```cpp
unsigned i_curve[] = {2,3};
unsigned j_curve[] = {0,1};

int mat[4];

lk.evals( i_curve, 2, j_curve, 2, mat );
```

and matrix ``mat`` contains (using Fortran addressing ``mat(i,j) = mat[i+2*j]``)
the following linking numbers:

|              |              |
| ------------ | ------------ |
| $L(c_2,c_0)$ | $L(c_2,c_1)$ |
| $L(c_3,c_0)$ | $L(c_3,c_1)$ |

A curve cannot be linked with itself: ``eval``, ``eval_mt``, ``evaluate`` and
``evals`` throw `LK::Error` if ``i == j`` (for ``evals`` if an index appears in
both ``i_curve`` and ``j_curve`` at an entry ``(i,j)`` asking for a curve against
itself, before any computation). The self linking of a curve is its writhe
(``writhe``). The MATLAB function ``lk`` fills the diagonal with ``L(i,i) = 0``.

All the errors are reported by exceptions of type `LK::Error`
(derived from `std::runtime_error`).

MATLAB interface
----------------

Two MEX functions are provided, ``lk`` and ``writhe``.

```matlab
[L,err] = lk(p1,p2,...,pn);
[W,err] = writhe(p1,p2,...,pn);
```

Each ``pk`` is a real, full, ``double`` matrix with the vertices of a closed
polygonal curve (the last vertex is joined to the first one), either
``3 x N`` (one point per column) or ``N x 3`` (one point per row), with
``N >= 3`` and finite entries.  A ``3 x 3`` matrix is read as ``3 x N``
(points are the columns).  An exactly repeated closing point is dropped
(option ``'DropClosing',false`` disables this).

|            |                                                        |
| ---------- | ------------------------------------------------------ |
| `L`        | ``n x n`` `int64` linking number matrix                |
| `L(i,j)`   | Linking number of curve `i` vs curve `j`, `L(i,i) = 0` |
| `err`      | error bound matrix, same size as `L`                   |
| `err(i,j)` | if `abs(err(i,j)) < 0.5` the `L(i,j)` is certified     |
| `W`, `err` | (`writhe`) ``n x 1`` vectors of writhe and error bound |

Failures raise MATLAB errors with identifiers ``LinkingNumber:lk:*`` and
``LinkingNumber:writhe:*`` (`badInput`, `badOption`, `nargin`, `nargout`,
`computation`).  Use ``help lk`` and ``help writhe`` for details.

Installation
------------

Download the toolbox from <https://github.com/ebertolazzi/LinkingNumber/releases>
and install as usual.  After installation compile the `mex` interface by
running ``CompileLK`` on the MATLAB command window (or ``CompileLK_cmake``),
then run ``setup`` to add the toolbox to the path.

Build from source
-----------------

The project uses CMake (>= 3.21) and a C++20 compiler.  The common tasks are
collected in a `Rakefile`:

| command            | action                                                 |
| ------------------ | ------------------------------------------------------ |
| `rake` / `rake build` | configure and build (Release) in `build/`           |
| `rake test`        | run the C++ tests with CTest                           |
| `rake mex`         | build the MATLAB MEX files into `toolbox/bin`          |
| `rake matlab_test` | run the MATLAB tests with `matlab -batch`              |
| `rake doc`         | documentation site in `doc_generate/build/html`        |
| `rake doc_install` | build the site and copy it into `docs/` (GitHub Pages) |
| `rake paper`       | build `doc_latex/main.pdf` with `latexmk -lualatex`    |
| `rake clean`       | remove `build/`                                        |

or, directly with CMake:

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
cmake --install build --prefix /usr/local
```

CMake options: `LK_BUILD_TESTS` (default ON when top level), `LK_BUILD_MATLAB`
(MEX files, needs `find_package(Matlab)`), `LK_BUILD_DOCS`, `LK_INSTALL`,
`LK_WARNINGS_AS_ERRORS`, `LK_SANITIZE="address,undefined"`.
Use the library from another project with

```cmake
find_package(LinkingNumber REQUIRED)
target_link_libraries(myapp PRIVATE LinkingNumber::linking_number)
```

or, as a subdirectory, `add_subdirectory(LinkingNumber)`.

### Numerical assumptions

The bounds refer to the **stored coordinates**. They assume binary arithmetic
with rounding to nearest, separate operations, and no harmful underflow or
overflow. CMake disables fast math and contraction on GCC and Clang and uses
strict floating-point arithmetic on MSVC. Use equivalent options when building
directly. The estimator rounds outwards, including the denominator near the
rejection threshold. Reduction order can change the bound.

Writhe includes rounding of the final scalar result, assuming a nearest
representation of π and absolute `atan2` error at most `8u` radians, where
`u = std::numeric_limits<T>::epsilon()/2`. This is a math-library assumption.
Linking uses `atan2` only for the final consistency check. See the
[error analysis](doc_latex/main.tex) for the estimates and hypotheses.

Documentation
-------------

The online documentation (C++ and MATLAB API, usage, references) is at
<https://ebertolazzi.github.io/LinkingNumber/>.
It is generated in `doc_generate/` (Doxygen + doxysphinx + Sphinx, see
`doc_generate/README-DOC.md`) with `rake doc` and published from `docs/`
with `rake doc_install`.

Citation
--------

If you use this work, please cite one or more of the works listed in the References section.
The source code is available at <https://github.com/ebertolazzi/LinkingNumber>.

References
----------

The algorithm used in the library is detailed in

- **Enrico Bertolazzi, Riccardo Ghiloni, Ruben Specogna**,
  *Efficient computation of Linking number with certification*, 2019,
  link at arxiv <https://arxiv.org/abs/1912.13121>

This implementation of the linking number has been used in the following
papers:

- **Ana Alonso Rodríguez, Enrico Bertolazzi, Alberto Valli**,
  *The curl-div system: theory and finite element approximation*,
  chapter of the book: *Maxwell’s Equations: Analysis and Numerics*,
  de Gruyter, 2019

- **Ana Alonso Rodríguez, Enrico Bertolazzi, Riccardo Ghiloni, Ruben Specogna**,
  *Efficient construction of 2-chains representing a basis of* $H_2(\Omega^-,\partial\Omega;\mathbb{Z})$,
  Advances in Computational Mathematics, vol.44, n.5, 2018

- **Ana Alonso Rodríguez, Enrico Bertolazzi, Riccardo Ghiloni, Ruben Specogna**,
  *Efficient construction of 2-chains with a prescribed boundary*,
  SIAM Journal on Numerical Analysis, vol.55, n.3, 2017

- **Ana Alonso Rodriguez, Enrico Bertolazzi, Riccardo Ghiloni, Alberto Valli**,
  *Finite element simulation of eddy current problems using magnetic scalar potentials*,
  Journal of Computational Physics, vol. 294, 2015

- **Ana Alonso Rodríguez, Enrico Bertolazzi, Riccardo Ghiloni, Alberto Valli**,
  *Construction of a finite element basis of the first de Rham cohomology group
  and numerical solution of 3D magnetostatic problems*,
  SIAM Journal on Numerical Analysis, vol.51, N.4, 2013
