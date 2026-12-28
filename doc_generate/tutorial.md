# LinkingNumber: C++ tutorial {#mainpage}

The library needs a C++20 compiler and lives in namespace LK. Include

```cpp
#include "linking_number.hh"
```

and create the manager (`float`, `double`, `long double` are supported),
giving the number of curves it can store:

```cpp
LK::LinkingNumber<double> lk( 2 );
```

## Loading curves

Point by point:

```cpp
lk.reset( 0 );
lk.add_point( 0, x0, y0, z0 );
// ...
lk.add_point( 0, xn, yn, zn );
lk.close_curve( 0 );      // the last point is joined to the first one
```

or from a whole range (`std::vector`, `std::span`, any input range) whose
elements satisfy LK::PointLike (members `x`, `y`, `z`) or are LK::Vec3:

```cpp
lk.add_curve( 1, pnts );
lk.add_curve( 1, curve, npts );   // double curve[npts][3]
```

## Linking number and writhe

```cpp
int L = lk.eval( 0, 1 );          // throws LK::Error if not certified
L = lk.eval_mt( 0, 1 );           // multi-threaded

double fraction;
lk.evaluate( 0, 1, L, fraction ); // certified when fraction < 0.5

double err;
double W = lk.writhe( 0, err );
```

With many curves stored, `evals` fills a matrix of linking numbers (Fortran
ordering, `mat[i+ni*j]`), computed in parallel. Linking requires disjoint closed chains in
distinct slots. The final residual check detects some violations of these
conditions. A shared vertex across slots raises `LK::Error`, as does a
result outside the public `int` range. The internal turn count uses
`std::int64_t`. Recompile code that uses `BigAngle` after this change.

To calculate writhe for several disjoint closed components, use
`add_segment` to store their edges in one slot. Exact equality of endpoint
coordinates defines incidence, independent of edge order. No separator
is needed. Each unordered nonincident pair is evaluated once. Positive
and negative integer weights use binary doubling and addition.
