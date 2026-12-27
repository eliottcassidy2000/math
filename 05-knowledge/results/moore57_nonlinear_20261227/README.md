# Degree 57, nonlinear matchings and the prime 71

**OPEN.** This work gives necessary conditions and a smaller sufficient certificate. It neither constructs nor rules out a degree-57 diameter-two Moore graph. All graph-conditional statements concern a simple graph with 3,250 vertices, valency 57, no triangles and no quadrilaterals. Compare [Less is Moore](https://arxiv.org/abs/2610.04815) for the search problem. No symmetry of the vertex set is assumed.

Fix a root. Each of its 57 neighbors heads a branch of 56 leaves. Each pair of branches is joined by a permutation matching. Between two branches the direct matching and all 55 two-step products hit every destination exactly once from each source. The same permutations occur in many such equations. The four questions below ask what survives this overlap.

| Question | Result | Where the proof uses shared data |
|---|---|---|
| Can independent $5\times11$ partitions be transported when arbitrary permutations inside blocks are allowed? | [At least 43 whole matchings fail](TRANSITIONS.md). This also holds for $11\times5$. | In the last possible failure pattern the same nine routes would have to reach at least twelve targets. |
| Can the failures be confined to a few loops at one leaf? | [At least 23 pentagons](LOCAL.md) break each such partition at each chosen leaf. | Two pairs of broken neighbors give incompatible correlations on the same branch. |
| Why does 71 occur? | [On contrasts the level-11 polynomial meets the normalized Moore equation at 71](SEVENTY-ONE.md). Arbitrary residues on **three full branches** extend to a $-8$ eigenfunction modulo 71. | A nonzero 7-mode confined to a triple would violate at least 2,136 equations on other branches. Its forward multiplier satisfies $29^7=25$ in the Fibonacci quotient. |
| How many unsigned words force completion? | [3,159 suffice](NINETY-ONE.md). The 91 missing words need no known coordinates or signs. | Pair uniqueness bounds how many opposite residues can conceal a fractional column. |

The third result concerns unrestricted **linear** functions. It does not extend permutations, prescribed alphabets on the remaining branches or partition systems. The first two concern precisely these discrete compatibility conditions. The 71-primary quotient is independent of the earlier [71-word estimate](../moore57_overlap_20261227/COMPLETE.md). At 92 missing words the new scalar estimates cease to decide the question.

## Geometric and arithmetic results

* [Six pairwise reports, two projections and a section](TILINGS.md). The binary comparison on each pair is the input. Its orientation and the mark must be retained. Projecting to scores gives a truncated octahedron. At slope $\sqrt5-2$ the section is a regular dodecahedron whose antipodal graph is Petersen. Its active and complementary triples include the disconnected three-edge carriers.
* [Four addresses](ADDRESSES.md). The switches generate the punctured multiplication orbit modulo five. At 17 the corresponding 15-cycle maps to both three and five. Actual signed Collatz basins have different fibre counts. The same note treats the two-dimensional examples, square-sum paths, and an explicit real/imaginary MRB deformation.
* [Dyadic perimeter](FRUIT.md). Positive integral triangle sides with perimeter $2^k$ exclude every integral fruit score. The equation without the perimeter hypothesis admits solutions. The proof requires neither abc nor a shtuka conjecture.
* [Tetrahedral stacks cut from square borders](FIGURATE.md). Using the cited exceptional-set estimates, for almost every large tetrahedral index one prescribed stack works in a whole run of square intervals, with many prime completions by four more stacks in each. The uniform result permits a product of two primes. The argument leaves the pointwise Pollock and Legendre problems and the exclusion of all subsequent Fermat primes open.

## What survives for further work

The [earlier full group result](../moore57_eleven_20261227/HOLONOMY.md) allows both alternating and symmetric transports. Individual words in those groups can exhibit the desired Fibonacci motion. The [moving affine obstruction](../moore57_overlap_20261227/MOVING.md) left the freedom to relabel within blocks. The new obstruction uses that freedom. The [paired floor readings](../moore57_eleven_20261227/TORUS.md#recovering-the-operator-from-integer-floor-data) supply the index, but their undifferenced weight matrix does not descend to the quotient.

**OPEN next test.** On four branches the internal graph is a cubic cover of $K_4$. A failure of unrestricted $-8$ interpolation there is equivalent to a nonzero 7-eigenfunction of that cover, over $\mathbb F_{71}$, whose four transported entries sum to zero at every exterior leaf and whose sum on each selected branch vanishes. Necessity follows from the orthogonal complement in [the three-branch proof](SEVENTY-ONE.md#three-entire-branches). Sufficiency follows by extending by zero and checking the root, parents and leaves. This formulation keeps the same external matchings for all four triples. A failure would constrain the graph. Surjectivity alone would give no compatible discrete partitions.

## Reproduction

**FINITE-EXACT.** In this directory with Python 3.10 or later, standard library and assertions enabled, run

```sh
for f in check_*.py; do
    python3 -B "$f" | diff -u "${f%.py}.out" - || exit 1
done
```

The adjacent notes specify the universes. The checks cover finite inequalities, orbits, designs and examples. The general deductions are written proofs, with external inputs linked at their use sites. No exhaustive Moore graph search or proof-assistant verification is claimed.
