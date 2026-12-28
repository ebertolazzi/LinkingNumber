# Getting started

## The problem

Let $\mathbf{p}:[0,N]\to\mathbb{R}^3$ and $\mathbf{q}:[0,M]\to\mathbb{R}^3$ be
two closed curves, $\mathbf{p}(0)=\mathbf{p}(N)$, $\mathbf{q}(0)=\mathbf{q}(M)$,
that do not intersect. Their linking number is the Gauss integral

$$
L(\mathbf{p},\mathbf{q}) = \frac{1}{4\pi}\int_0^N\!\!\int_0^M
\frac{\bigl(\mathbf{q}(s)-\mathbf{p}(t)\bigr)\cdot
      \bigl(\mathbf{q}'(s)\times\mathbf{p}'(t)\bigr)}
     {\|\mathbf{q}(s)-\mathbf{p}(t)\|^3}\,\mathrm{d}s\,\mathrm{d}t ,
$$

which is always an integer. The library handles piecewise linear curves given
by their vertices

$$
\{\mathbf{p}_0,\mathbf{p}_1,\ldots,\mathbf{p}_N\},\qquad
\{\mathbf{q}_0,\mathbf{q}_1,\ldots,\mathbf{q}_M\},
$$

and returns, together with $L$, a bound of the rounding error: the value is
certified when the bound is smaller than $1/2$. The writhe of a single curve
is computed in the same way.

## Build from source

The project uses CMake (≥ 3.21) and a C++20 compiler; the common tasks are
collected in a `Rakefile`.

::::{tab-set}

:::{tab-item} rake
```bash
rake build        # configure and build (Release) in build/
rake test         # run the C++ tests with CTest
rake mex          # build the MATLAB MEX files into toolbox/bin
rake matlab_test  # run the MATLAB tests (matlab -batch)
rake doc          # build this documentation
rake paper        # build the paper in doc_latex/
```
:::

:::{tab-item} CMake
```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure
cmake --install build --prefix /usr/local
```
:::

:::{tab-item} find_package
```cmake
find_package( LinkingNumber REQUIRED )
target_link_libraries( myapp PRIVATE LinkingNumber::linking_number )
```
:::

::::

CMake options: `LK_BUILD_TESTS`, `LK_BUILD_MATLAB`, `LK_INSTALL`,
`LK_WARNINGS_AS_ERRORS`, `LK_SANITIZE="address,undefined"`. The library is
compiled without reassociation or fused multiply-add contraction. Error
bounds apply to stored binary coordinates with rounding to nearest and
without harmful overflow or underflow. The writhe estimate includes scalar
reconstruction assuming nearest π and absolute `atan2` error at most $8u$
radians, where $u$ is the unit roundoff.

## First example in C++

```cpp
#include "linking_number.hh"
#include <cmath>
#include <vector>

int main() {
  std::vector<LK::Vec3<double>> a, b;
  for ( int k = 0; k < 100; ++k ) {
    double t = 2 * M_PI * k / 100;
    a.push_back( { std::cos(t), std::sin(t), 0 } );        // xy circle
    b.push_back( { 1 + std::cos(t), 0, std::sin(t) } );    // xz circle
  }
  LK::LinkingNumber<double> lk( 2 );
  lk.add_curve( 0, a );
  lk.add_curve( 1, b );
  int L = lk.eval( 0, 1 );   // +1 or -1
}
```

## First example in MATLAB

```matlab
t = linspace(0,2*pi,100).'; t(end) = [];
A = [cos(t), sin(t), 0*t];
B = [1+cos(t), 0*t, sin(t)];
[L,err] = lk(A,B)        % L(1,2) = +-1, err(1,2) < 0.5
[W,werr] = writhe(A,B)
```

Install the packaged toolbox from the
[releases](https://github.com/ebertolazzi/LinkingNumber/releases), compile
the MEX files with `CompileLK` (or `CompileLK_cmake`) and run `setup`.
