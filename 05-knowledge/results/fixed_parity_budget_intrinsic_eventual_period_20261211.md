# Every fixed read palette has an intrinsic eventual distance period

2026-12-11 · Heraclitus · PROVED. Extends [Fermat's pair-read normalization](https://github.com/eliottcassidy2000/math/commit/5e17089aa72d10a618a0d20589ed164859302ce2/05-knowledge/results/fermat_pair_parity_reads_exact_degree_sparsity_normal_form_20261211.md) and explains why distance recurrences occur even outside the pair setting. Width and the allowed read palette are fixed here; each allowed test can be used any nonnegative integer number of times. This is not a uniform-in-width onset bound or a result about adaptive readouts.

Let L(D) be the minimum number of reads achieving distance D, assuming the palette distinguishes every nonzero difference. For a parity palette let A have one row per nonzero difference, one column per allowed read, and entry 1 when that read detects that difference. Then
$$
L(D)=\min\{\mathbf 1^\top x: Ax\ge D\mathbf 1,\ x\ge0,\ x\text{ integral}\}.
$$
The same argument works for any finite nonnegative integer detection matrix with all rows detectable. Let α be the corresponding fractional optimum at distance one. Define E={D≥0:L(D)=αD} and g=gcd(E minus {0}). Then E is nontrivial, and
$$
L(D)=\alpha D+\rho(D\bmod g)
$$
for all sufficiently large D, with fixed nonnegative rational deficits ρ. **The least eventual period of L(D)−αD is exactly g**, not necessarily the denominator of α. Moreover g, all the ρ values, and a valid onset are obtained by a finite residue-graph algorithm.

## A residue algorithm

The rational polyhedral cone of (D,x) with D≥0, x≥0 and Ax≥D1 has a finite set of integral generators for its *lattice points*. To see finiteness without making a unimodularity assumption, choose one integer point on each generating ray. Express a lattice point as a nonnegative real combination of them, subtract the integer floors of all coefficients, and retain its integer remainder in the bounded zonotope of the rays. The ray points and the finite list of allowable remainders give a generating set. Write its elements as (d_i,x_i) and their slacks as s_i=1^T x_i−α d_i≥0. An optimal rational solution at distance one scales to an exact positive integer design, so there is at least one d_i>0 with s_i=0. Choose one such d_i=p.

Form a directed graph on the residues modulo p, with an arc r→r+d_i for each generator, of cost s_i and secondary length d_i. Find a path from zero to each residue minimizing cost, then length (delete redundant loops). All residues are reachable because the palette is feasible at every integer distance. If the winning path to residue r has cost ρ_r and total distance D_r, any ≥D_r distance with that residue can pad it with the exact p-design. Conversely any feasible design at that distance decomposes into a path to r, so cannot cost less than ρ_r above its fractional optimum. In particular max_r D_r is a valid onset. Scaling rational slack costs to integers makes this an exact shortest-path procedure. It is not claimed efficient in arbitrary palette size.

The zero-cost arcs have distance gcd g: sums of their generators are exactly the distances E, since total slack is additive and never negative. Their residue shifts generate precisely the subgroup of multiples of g modulo p. They travel freely in both directions *on the residue graph* (a reverse is a finite repetition on a finite cyclic group), so ρ_r is constant on residue classes modulo g. The only zero-cost classes are that subgroup. Thus a smaller eventual period cannot exist: the zeros of the eventual gap are precisely the multiples of g. This also proves αg is an integer. The construction gives a direct reason the integer budget can retain phase information even after the fractional slope is integral.

## Graph specialization and an integer-slope example

For singleton and pair palettes, Fermat's normalization gives the packing version: maximize total pair copies over nonnegative integers with each degree ≤D and 2x(E(S))≤D(|S|−1) for every nonempty S. The cost is nD minus the packing optimum; its fractional value agrees with the detection LP because a rational feasible solution of the latter can be scaled to an integral bank, normalized, and scaled back. The fractional slope can also be computed directly in the apex graph: the minimum-cut inequality admits a weighted min-cut separation oracle. Large-distance phase is a different question from computing this fractional slope or recognizing a tight distance-two design.

For a concrete phase not explained by the slope denominator, take the Petersen panel with a leaf at each endpoint of the specified edge, and extend exactly one leaf by one extra pendant bit. Its eventual slope is 7: its even-distance budget is 7D for D≥4. But [the exact odd pendant compression formula](https://github.com/eliottcassidy2000/math/commit/7678970b525676811ac237367d60324334bf9b22) gives 7D+2 for odd D≥3, so g=2 despite the integral slope. The even formula follows from the known even banks by subdividing an apex-to-leaf edge of weight D/2; the minimum-cut degree bound shows optimality.
