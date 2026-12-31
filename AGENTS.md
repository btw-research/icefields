# Check a measurement before comparing runs

A caller wants to decide whether six spin-ice measurements can be compared or whether a conversion went wrong. Mixing totals with averages can make one row look impossible. Check the units and shared sampling first, then use a negative margin to narrow down what to revisit.

## Choose an entry point

- Given one row, use [`slacks`](src/Checks.jl). It takes a named tuple with fields `H, W2, L2, M2, W3, W4`. Supply the number of primitive cells for totals, one for per-cell averages. With exact inputs use `Rational{BigInt}`. A negative margin outside numerical and rounding error rejects the row under the [assumptions](docs/MOMENTS.md#read-the-margins).
- Given a kernel and sign arrays, use [`from_real` and `observables!`](src/IceFields.jl). The latter returns totals. For an unnormalized full forward FFT on axes 3–5 use `FieldPlan`. Pass a separate Float64 output array to `field!` for the bare field. [`van_der_waals`](src/Interactions.jl) builds a kernel for one explicit choice of images.
- Decline requests to infer an interaction, equilibrium or a probability of validity. [This passing row](examples/table.jl) is impossible by the [joint argument](docs/MOMENTS.md#an-impossible-row-with-seven-positive-margins).

## Install and check the checkout

Use Julia 1.11.5 from the checkout root. Julia reads [Project.toml](Project.toml) and the [1.11 manifest](Manifest-v1.11.toml) here and looks for its package tests under [test/](test/runtests.jl). Instantiation downloads dependencies including FFTW artifacts and writes the Julia depot. The tested versions are FFTW.jl 1.10.0 and FFTW 3.3.11. Use one CPU thread for comparisons.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/first.jl
julia --project=. examples/table.jl
julia --project=. examples/translate.jl
```

The [first example](examples/first.jl) uses a synthetic identity interaction. Each spin is twice the physical z component. Multiply the bare field by that sign and divide by two to obtain `u`. The second and fourth moments per cell are 1/4 and 1/16. Halving the fourth moment alone changes the variance of `u²` from zero to −1/32. The exact example prints seven positive margins but inconsistent bounds 7/2 and 9/4. The [translation](examples/translate.jl) checks that a displacement of +1 uses the previous cell on the first primitive axis.

## Call the library from another project

Keep this checkout available and set `ICE_ROOT` to its absolute path. Save the following as `caller.jl` in a different directory. This uses the checkout as the active Julia environment and needs no global package registration. The examples, tests and notes are checkout files.

```julia
using IceFields
shape = (2,3,4)
N = prod(shape)
x = [s <= 2 ? 1 : -1 for s in 1:4, i in 1:2, j in 1:3, k in 1:4]
K = zeros(4,4,shape...)
for s in 1:4
    K[s,s,1,1,1] = 2
end
p = from_real(K)
f = field!(zeros(size(x)),p,x)
@assert maximum(abs, f .- 2 .* x) < 1e-12
o = observables!(p,x)
@assert abs(o.W4 / N - 1) < 1e-12
println(o.W2 / N, " ", o.W4 / N)
changed = merge(o, (W4=o.W4/2,))
println(slacks(changed; cells=N).squared_variance)
```

From the caller's directory run

```sh
julia --project="$ICE_ROOT" caller.jl
```

The field is now twice the spin sign. Check by hand that `u=1`, so both moments must be one. Expect the last line near −0.5. Replacing one sign by zero must raise `ArgumentError` in the field calculation.

## Preserve the model

Use one-based arrays, positive primitive periods and input signs ±1. Verify two plus and two minus signs on each of the two tetrahedra per cell before interpreting the seven margins together. See [coordinates and pair counting](docs/MOMENTS.md#supply-a-field). The library checks dimensions and signs but leaves the ice rule to the caller.

The real kernel has dimensions `(4,4,nx,ny,nz)`. The first two indices are output and input sublattice. Store output minus input displacement modulo each period, plus one for indexing. A plan copies the interaction and owns mutable work arrays. Reuse it sequentially with the same kernel and shape. Give each task its own plan. Keep inputs, outputs and scratch storage separate.

For an image sum, record the cutoff, representative and `finite` choice. Check convergence yourself. A synthetic identity kernel is useful for scaling checks, even though the physical interaction excludes self and nearest neighbors.

## Verify changes

From the checkout root run

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. test/tuned.jl
```

After changing contractions or indexing, check the [direct dense reference](test/direct.jl) on small grids. It uses the same rounded inputs and counts ordered neighbors independently. Running dense checks on large grids would require storage quadratic in the number of sites. For FFT changes, also check all 228 assertions with [measured FFT plans](test/tuned.jl). Timings and low bits can vary. For changes to the diagnostic, expand the [synthetic rows](test/runtests.jl) and recheck the [proof](docs/MOMENTS.md). No simulation files are needed. These commands write results to stdout and may compile packages in the depot.

Record [the citation](CITATION.cff), revision, kernel convention and normalization. Read [NOTICE](NOTICE) and [LICENSE](LICENSE) before sharing code or prose.
