# Working with periodic spin data

## Check a table

Before comparing runs, check whether all six entries could describe the same ensemble. Use [`slacks`](src/Checks.jl) on a named tuple of totals with the actual cell count, or on per-cell values with `cells=1`. Make sure each entry uses the same configurations and weights, two plus and two minus signs per tetrahedron and the [same units](docs/MOMENTS.md#supply-a-field).

A negative margin beyond the propagated rounding and numerical error calls for checking the columns, units and sampling. In the [identity example](examples/first.jl), halving W4 alone makes the variance of the squared field negative. The [exact counterexample](examples/table.jl) proves that passing all seven tests does not establish that an ensemble exists.

## Measure a configuration

For a sequence of sign arrays with the same periodic interaction, prepare [one plan](src/IceFields.jl) and reuse it sequentially. `observables!` gives the six totals. Compare with [direct sums](test/direct.jl) before changing the normalization or the ordered neighbor pairs. The [tests](test/runtests.jl) include small rectangular grids and a one-cell case where several bonds coincide.

The input is a configuration you already have. Sampling new configurations, checking equilibration and reconstructing the interaction from a measurement table are outside the library.

## Check a periodic field

An interaction from a different code can shift a field backwards if the two codes index displacement in opposite directions. Try the [one-cell translation](examples/translate.jl) with an odd period. It checks a prepared plan twice against `circshift` after reversing every spin. The supplied kernel uses output position minus input position, reduced modulo each period.

A correct shift only checks indexing and scale. With a [finite image sum](docs/MOMENTS.md#choose-periodic-images), vary the radius and representatives separately before drawing conclusions about convergence.
