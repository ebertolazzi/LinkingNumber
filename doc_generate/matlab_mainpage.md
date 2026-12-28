# LinkingNumber MATLAB toolbox {#mainpage}

Two MEX functions compute certified linking numbers and writhe of closed
polygonal curves. Run `setup` once (from `toolbox/`) before using them.

| Function | Purpose |
|----------|---------|
| `[L,err] = lk(p1,...,pn)` | `n x n` `int64` matrix of linking numbers and error bounds |
| `[W,err] = writhe(p1,...,pn)` | `n x 1` vectors of writhe and error bounds |

Each `pk` is a real, full, `double` matrix, `3 x N` or `N x 3` (`N >= 3`),
with the vertices of a closed curve; the last vertex is joined to the first.
`L(i,j)` is certified when `err(i,j) < 0.5`. Errors have identifiers
`LinkingNumber:lk:*` and `LinkingNumber:writhe:*`.

```
t = linspace(0,2*pi,100).'; t(end) = [];
A = [cos(t), sin(t), 0*t];      % unit circle in the xy plane
B = [1+cos(t), 0*t, sin(t)];    % circle in the xz plane, linked with A
[L,err] = lk(A,B)               % L(1,2) = +-1, err(1,2) < 0.5
```
