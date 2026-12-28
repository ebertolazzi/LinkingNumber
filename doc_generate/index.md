# LinkingNumber

```{image} images/icon.png
:alt: LinkingNumber
:class: spl-logo
:align: center
:width: 260px
```

<p class="spl-tagline">
Certified computation of the linking number and of the writhe of closed
polygonal curves: a C++20 library with a MATLAB interface.
</p>

<p class="spl-tagline">
Source code on GitHub:
<a href="https://github.com/ebertolazzi/LinkingNumber">ebertolazzi/LinkingNumber</a>
</p>

Given two closed curves $\mathbf{p}$ and $\mathbf{q}$ in $\mathbb{R}^3$ that
do not intersect, the **linking number** is the Gauss double integral

$$
L(\mathbf{p},\mathbf{q}) = \frac{1}{4\pi}\oint_{\mathbf{p}}\oint_{\mathbf{q}}
\frac{(\mathbf{q}-\mathbf{p})\cdot(\mathrm{d}\mathbf{q}\times\mathrm{d}\mathbf{p})}
     {\|\mathbf{q}-\mathbf{p}\|^3}\in\mathbb{Z}.
$$

For polygonal curves the library evaluates it in closed form, segment pair by
segment pair, and returns together with the integer result a rigorous bound on
the floating-point error: the result is **certified** when the bound is below
$1/2$.

```cpp
#include "linking_number.hh"

LK::LinkingNumber<double> lk( 2 );
lk.add_curve( 0, curve_a );     // any range of points with x, y, z
lk.add_curve( 1, curve_b );
int L = lk.eval( 0, 1 );        // throws LK::Error if not certified
```

## Explore the documentation

::::{grid} 1 2 3 3
:gutter: 3

:::{grid-item-card} {octicon}`rocket;1.5em;sd-mr-1` Getting started
:link: usage
:link-type: doc

Build the library and the MEX files, run the tests, first examples in C++
and MATLAB.
:::

:::{grid-item-card} {octicon}`code;1.5em;sd-mr-1` C++ API reference
:link: index_CPP
:link-type: doc

Class `LK::LinkingNumber`, the point concepts and `LK::Error`, generated from
the header comments.
:::

:::{grid-item-card} {octicon}`graph;1.5em;sd-mr-1` MATLAB toolbox
:link: index_MATLAB
:link-type: doc

The MEX functions `lk` and `writhe`.
:::

:::{grid-item-card} {octicon}`book;1.5em;sd-mr-1` Citation
:link: citation
:link-type: doc

The arXiv paper describing the method, the source repository and related works.
:::

:::{grid-item-card} {octicon}`law;1.5em;sd-mr-1` License & author
:link: LICENSE
:link-type: doc

BSD 2-clause license. Written by Enrico Bertolazzi, University of Trento.
:::

::::

```{toctree}
:hidden:
:maxdepth: 2

Getting started <usage>
C++ API <index_CPP>
MATLAB <index_MATLAB>
Citation <citation>
Author <author>
License <LICENSE>
```
