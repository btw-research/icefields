# Fields, margins and periodic images

This note derives the [table checks](../src/Checks.jl) and specifies the conventions in [IceFields](../src/IceFields.jl). All examples use synthetic inputs. The equations apply to the spin observables described in [Shah et al., Eqs. 6 and 24–29](https://arxiv.org/pdf/2301.04657v2#page=9).

## Supply a field

Use one-based real arrays. For $N=n_x n_y n_z$ primitive cells,
`x` has shape `(4,nx,ny,nz)` with entries ±1, twice the spin z component.
`K` has shape `(4,4,nx,ny,nz)`. Supply the full dimensionless interaction
with $V=1$. The bare field and its signed version use the convention

$$f_{a,r}=\sum_{b,s} K_{ab}(r-s)x_{b,s},\qquad u_{a,r}=x_{a,r} f_{a,r}/2.$$

Index each displacement by one plus its residue modulo the corresponding
positive period. Use `p = from_real(K)` or `FieldPlan(fft(K,(3,4,5)))`
with the full unnormalized forward transform from FFTW.jl. The latter
checks conjugate symmetry to $10^{-12}$ times the largest magnitude
in each input-output sublattice pair. The plan
copies the kernel, stores half the real-input spectrum and divides by
$N$ for the unnormalized inverse FFT. Reuse it sequentially. Give each
concurrent task its own plan and output buffer. Keep plan internals private.

`field!(zeros(size(x)),p,x)` returns the filled Float64 buffer.
`observables!(p,x)` returns dimensionless totals. Divide by $N$ for

$$ (H,W2,W3,W4)/N = (E[u],E[u^2],E[u^3],E[u^4]) $$

where $E$ averages over all $4N$ sites. The other two totals are

$$L2=\frac{109}{1728}\sum_{ij} f_i f_j,\qquad M2=\frac{20}{432}\sum_{ij} x_i x_j f_i f_j.$$

Count every ordered pair of distinct corners per tetrahedron, retaining
multiplicity on tiny grids. At each cell take sublattices 1–4 together,
then take them shifted respectively by zero and the three positive
primitive unit translations. Ice requires two signs of each kind on
every tetrahedron. The evaluator checks signs only. The third pair identity below needs the ice rule. The field itself can be computed on any supplied signs.

## Read the margins

Call `slacks(o; cells=N)` on totals or set `cells=1` on per-cell values.
Write $h,w,t,f$ for the four moments above and $l=108L2/(109N)$,
$m=27M2/(20N)$. For an average over configurations use the same weights for every entry. The first three margins follow by expanding squares.
With $A$ the tetrahedron average and corners ordered ++−−,

- $l+2w=A[(\sum x_i u_i)^2]/2$
- $m+2w-8h^2=A[(\sum u_i-4h)^2]/2$
- $4w-l-m=A[(u_1-u_2)^2+(u_3-u_4)^2]$

Each site occurs twice. The remaining margins are the variances of
$u$ and $u^2$, the Cauchy–Schwarz difference $wf-t^2$ and the determinant
$(w-h^2)(f-w^2)-(t-hw)^2$ of the covariance matrix of $u$ and $u^2$. All remain nonnegative under common
ensemble averaging. Margins scale with different powers of the field.
Check rounding, units, shared samples and numerical error before drawing
conclusions. The code evaluates observables on supplied signs. It cannot
identify a kernel, test independence or establish equilibrium.

## An impossible row with seven positive margins

Run [the exact example](../examples/table.jl) or enter this per-cell row in Julia after `using IceFields`.

```julia
r = (H=0//1, W2=1//1, L2=0//1, M2=-25//18, W3=4//1, W4=18//1)
slacks(r; cells=1)
```

The seven margins are $2,1/8,47/8,1,17,2,1$, all positive.
Here is why even those margins cannot certify existence.

Pick a configuration from the proposed common ensemble, then a uniform
tetrahedron. Write $a$ for its mean of $u$ and $b$ for its mean of $u^2$.
The second margin gives $E[a^2]=1/64$ since $h=0$.
Each site occurs twice, so $E[b]=1$. Squaring a sum of four nonnegative
terms gives at least the sum of their squares. Thus $E[b^2]\ge E[u^4]/4=9/2$
and $E[(b-1)^2]\ge 7/2$.

On the other hand, the square of a mean is at most the mean square.
Applying that fact within each tetrahedron gives

$$E[(b-4a-1)^2]\le E[(u^2-4u-1)^2]=18-8\cdot4+14+1=1.$$

The triangle inequality for root mean squares now bounds the root mean
square of $b-1$ by $1+4/8=3/2$. Squaring gives $9/4$, below $7/2$.
This contradiction uses a relationship between site and tetrahedron
measurements that the seven separate checks miss.

## Choose periodic images

`van_der_waals((nx,ny,nz); images=m)` sums $(a/r)^6$ over a cube of
copies indexed from −m to m per axis, excluding self and nearest
distance $a$ before folding. Representatives lie in $(-n/2,n/2]$
per primitive axis or start at zero with `centered=false`. Finite
cutoffs can break exchange symmetry. Vary the radius and representatives
to check sensitivity. With `finite=true`, periods must exceed one.
The helper also deletes folded self and nearest bonds and averages
with the transpose, defining a different model.
