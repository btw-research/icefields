# IceFields.jl

Use Julia to check six spin-ice measurements for contradictions or compute them from a periodic array of spins.

## Can I trust this row?

You have six averages from a simulation and want to compare them with another run. A missing factor of two in one column can make the row impossible, even when every number looks reasonable. You can sometimes catch it [without rerunning the simulation](APPLICATIONS.md#check-a-table).

The reverse is harder. [One impossible row](examples/table.jl) passes **all seven checks** with room to spare. A negative margin can tell you to stop. Seven positive margins cannot give you the all clear.

## What's inside

- [`slacks`](src/Checks.jl) checks a row of totals or per-cell averages, including exact rational values.
- [`IceFields`](src/IceFields.jl) prepares a periodic interaction once, then computes the field and six totals for each spin array. [Image sums](src/Interactions.jl) are optional.
- [Worked examples](examples/first.jl), [tests against direct sums](test/direct.jl) and a [second FFT calculation](test/tuned.jl) help check the units, signs and numerical accuracy.
- [The derivation](docs/MOMENTS.md) explains the seven inequalities and proves why the passing row is impossible.

## The check you can do by hand

A spin points one way or the other. Write its sign as `x`, the field at the same site as `f` and their signed product divided by two as `u = x f / 2`. Four measurements per cell, `H, W2, W3, W4`, are the averages of `u, u², u³, u⁴` over sites.

Give 48 spins on a 3 × 2 × 2 grid an artificial identity interaction, so `f = x` at every site. Every `u` is now 1/2. Compare these two rows.

| Per cell | W2 | W4 | Variance of u², W4 − W2² |
| --- | ---: | ---: | ---: |
| Identity field | 1/4 | 1/16 | 0 |
| Halve W4 alone | 1/4 | 1/32 | −1/32 |

A variance is an average of squares. It cannot be negative. Check the W4 conversion before interpreting a change in the physics.

## Quick start

From the checkout root with Julia 1.11, install the dependencies once. This downloads packages and binary artifacts into the Julia depot.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

Run the 12-cell example.

```sh
julia --project=. examples/first.jl
```

Expect W2 near 0.25 and W4 near 0.0625 per cell. The last line gives variances near 0 and −0.03125. The second value rejects the altered row.

## Use your own data

- [Check a table](APPLICATIONS.md#check-a-table). Pass `slacks(row; cells=N)` the totals `H, W2, L2, M2, W3, W4` and the number of primitive cells. Use `cells=1` for averages already divided by the cell count. Compare each margin with its own rounding and numerical error.
- [Measure another configuration](APPLICATIONS.md#measure-a-configuration). With `N = nx × ny × nz` cells, supply `x` of shape `(4,nx,ny,nz)` containing ±1 and `K` of shape `(4,4,nx,ny,nz)`. Run `p = from_real(K)` once and `observables!(p,x)` for each array. Divide each total by N for per-cell values. Each plan owns mutable scratch arrays. Use a separate plan for each concurrent task.
- [Check the direction of a shift](APPLICATIONS.md#check-a-periodic-field). Compare `field!` with a known translation before using an interaction from another program. The caller supplies the output array.

## How closely do two methods agree?

On four small grids, including unequal periods, [216 checks](test/runtests.jl) compare the two FFT inputs with a direct calculation at 192-bit precision and check invariance under reversing all signs. Both calculations start with the same rounded inputs.

A [full complex FFT](test/tuned.jl) also checks the packed real FFT on 40 configurations, including two interaction conventions on an 8 × 8 × 8 grid. Both use measured plans and one FFT thread. The acceptance limit is 5 × 10⁻¹¹ for absolute field error and for each total's error divided by the larger of one and the absolute reference value. The comparison measures agreement. It gives no speed estimate.

## What seven checks can miss

The spin-ice rule requires two signs of each kind on every tetrahedron, a group of four neighboring sites. Four measurements are moments of the signed field. Two also involve neighboring pairs. A row can satisfy separate bounds on the sites and the pairs while giving conflicting information about the same tetrahedra.

```sh
julia --project=. examples/table.jl
```

All seven margins are positive. Yet the [same squared deviation](docs/MOMENTS.md#an-impossible-row-with-seven-positive-margins) would have to be at least 7/2 and at most 9/4. The example checks that contradiction exactly for this one row.

## Limits

Use one common set of configurations and weights with the [stated normalizations](docs/MOMENTS.md#supply-a-field). The evaluator checks signs. It leaves the ice rule to you. Finite image sums depend on the cutoff and representatives. Neither the checks nor the FFT can determine whether a sampler reached equilibrium.

## Reproduce the comparisons

```sh
julia --project=. -e 'using Pkg; Pkg.test()'
julia --project=. test/tuned.jl
```

The second command prints the worst errors for each of five cases with eight inputs apiece. Expect 228 checks to pass. See the [caller and test guide](AGENTS.md) for a changed input, independent check and pinned setup.

## Credit and terms

The observables follow J. Shah, G. Nambiar, A. V. Gorshkov and V. Galitski, [Phys. Rev. X 15, 011025 (2025)](https://doi.org/10.1103/PhysRevX.15.011025), Eqs. 6 and 24–29. See the [paper](https://arxiv.org/pdf/2301.04657v2#page=9) and [authors’ archive](https://doi.org/10.5281/zenodo.14709542). The examples here use synthetic inputs.

[Cite IceFields.jl](CITATION.cff) by Nick Oak and include the revision. OpenAI Codex assisted with development, tests and writing. This work has not been peer reviewed.

[PolyForm Noncommercial 1.0.0](LICENSE) covers software including snippets. [CC BY 4.0](NOTICE) covers original writing. Requests for [separate commercial software terms](https://github.com/btw-research/icefields/issues) are public. Omit confidential details.
