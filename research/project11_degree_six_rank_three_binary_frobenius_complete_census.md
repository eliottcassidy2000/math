# Complete binary degree-six census of rank-three Frobenius erasure banks

**PROVED analytically, with complete finite replay.** The [two-line model](https://github.com/eliottcassidy2000/math/blob/948fd5a1d85f3a600d4bef8f28045d1102950c64/research/project11_degree_six_rank_three_two_phase_lines_exact_erasure_cost.md) and the [degree-seven Fano census](https://github.com/eliottcassidy2000/math/blob/3e4c4170e1521b395ec5dbca7dd1f14929b5468d/research/project11_fano_degree7_exact_exceptional_witness_orbits_20261215.md) suggest different bad configurations. For rank three in F_64 there are exactly three types. This is an actual classification of model coefficient spaces, not a claim that the released auxiliary chooses any of them.

Let W be a three-dimensional F_2 coefficient subspace of F_64. A triple of the six exponents is bad if its Frobenius rows are dependent over F_64. Under cyclic shift the 20 triples fall into orbits represented by {0,1,2}, {0,2,4}, {0,1,3}, {0,2,3}, of sizes 6,2,6,6. Dependence is preserved by shifts. Consecutive triples are independent by Moore's theorem; the alternating triples are bad exactly if the F_4-span of W has dimension less than three. It cannot have dimension one by F_2 dimension.

## Why mixed triples fail only on scalar copies of F_8

The remaining two orbits are controlled by a sparse subspace polynomial. If {0,1,3} is bad, there is an equation x⁸=A x²+B x on W. The highest term cannot be absent (a nonzero polynomial of degree <=2 could not have eight roots), and B is nonzero since otherwise the polynomial is a square over the perfect field and has fewer than eight distinct roots. Raising to the eighth power and substituting x⁸=A x²+B x and x¹⁶=A²x⁴+B²x² gives, on W,
```
x = x⁶⁴ = A^10 x⁴ + (A^8 B²+B^8 A)x² + B^9 x.
```
The polynomial difference has degree at most four, so is identically zero. Thus A=0.

If {0,2,3} is bad, the same degree and separability arguments give x⁸=A x⁴+B x with B nonzero. Compute
```
x¹⁶ = A³x⁴ + B²x² + A²B x,
x³² = (A⁷+B⁴)x⁴ + A⁴B²x² + A⁶B x.
```
In x⁶⁴=A⁸x³²+B⁸x⁸ the x² coefficient is A^12 B². The equality x⁶⁴=x on W again makes the degree-four polynomial difference zero and forces A=0. In either case x⁸=B x on W, so dividing by one nonzero element of W identifies W with F_8. Conversely any scalar F_8 has exactly three projective Frobenius phases, indexed mod 3, and its good triples are exactly one per residue mod 3 (the three distinct phases are consecutive after reducing exponents, hence independent).

## Counts and universal prices

There are 1395 three-spaces over F_2 in dimension six by counting ordered bases. The nine scalar F_8 spaces are counted by 63/7. Each has F_4-rank three because the product of F_4 and F_8 inside F_64 spans F_64. There are exactly 315 spaces of F_4-rank two: choose one of the 21 F_4 planes in F_4³ and then one of its 15 F_2 hyperplanes. Such a hyperplane cannot lie in an F_4 line by dimension. This leaves 1071 spaces whose every triple is good. In summary:

- **1071** spaces: every triple good; minimum bank sizes for 0,1,2,3 erasures are 3,4,5,6.
- **315** spaces: only the even and odd triples are bad; minimum sizes 3,4,6,impossible. Their exact unequal-weight criterion is the two-parity-line load test.
- **9** spaces: good triples must meet all three mod-3 phases; minimum sizes 3,6,impossible,impossible.

A bank that works for **all** rank-three witnesses needs 3 copies without erasure (any consecutive triple suffices), all 6 for one erasure, and cannot survive two. Indeed each of the three mod-3 phases must appear twice to tolerate one erasure for a scalar F_8 packet; a six-copy bank works for the other types too. If testing only witnesses with all six projective phases distinct, omit the nine scalar F_8 spaces: the universal sizes are then **3,4,6,impossible**. Four with a 2+2 parity split jointly avoid the only two possible bad triples.

**Replay.** Enumerating all independent binary triples in F₂[a]/(a⁶+a+1), deduplicating their seven nonzero elements, and checking all 20 triples gives exactly the counts above. The proof does not rely on that enumeration. The two-line sector is full return period after normalization; the excluded nine explain why periodicity must be defined projectively, not by whether one arbitrary nonzero scalar multiplier happens to have a full algebraic orbit.

The result keeps the same named coefficient frame throughout. It neither determines the locus of actual [Project 11](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-11/src/P/M63074.lean#L99-L120) witnesses nor supplies a bounded integral pivot across primes.
