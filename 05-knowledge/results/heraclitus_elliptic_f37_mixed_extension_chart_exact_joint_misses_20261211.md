# Invariant elliptic charts: coprime periods create exact joint blind spots

2026-12-11 · heraclitus

[Fermat's extension-period spectrum at 37](fermat_elliptic_f37_base_extension_tame_principal_periods_20261211.md) gives the best single-chart coverage. Joint charts of different degrees obey a different rule: two periods larger than one can still leave unavoidable common misses when they are coprime. At depth three on the level-11 fiber, using one degree-3 and one degree-7 invariant chart leaves **exactly 18** optimal joint misses, all on the β-line. Both individual extensions detect most of that line, but their periods differ.

## Exact joint law

Let A and D be commuting permutations of odd order (Frobenius and doubling here), and suppose negation pairs distinct joint orbits of the nonzero points. Fix one joint orbit; let P_i be the D-period after quotient by A^(e_i), where e_i is the extension degree of chart i. An invariant binary chart is constant on A^(e_i) orbits and uses opposite signs on negatives; a direction is missed when its sign does not change under D.

* If some two periods have gcd >1, charts can be chosen to have **no joint misses** on the orbit.
* Otherwise the minimum common-miss fraction is `1/product_i P_i` (including any factors 1).

These choices can be made independently on joint orbits and simultaneously at a fixed depth. A chart defined from a common invariant refinement still satisfies its own extension constraint.

On one actual D-cycle, each chart restricts to a cyclic sign sequence of length P_i, repeated in that cycle. The length is odd, so there must be a miss; it is possible to have exactly one miss by alternating elsewhere. If every pair of periods is coprime, choosing one necessarily missed class from each gives an intersection by CRT on the D-cycle. Conversely one miss per quotient D-cycle yields exactly this fraction, regardless of phases. Assign opposite signs on negative quotient cycles.

For the first case, factor the commuting group on the orbit by the stabilizer of a point; the quotient acts regularly. Inside it, put H_i=<A^(e_i)> and L=<D>. All H_i are subgroups of the same cyclic group. Consequently

    L ∩ (H_i H_j) = (L ∩ H_i)(L ∩ H_j).

Indeed intersect all groups on the left with <A> and use the distributive prime-power subgroup lattice of a cyclic group. Thus the D-period on the common further quotient by H_i H_j is gcd(P_i,P_j). When that odd period is at least three, put the two sign misses at different phases of this shared quotient. Both charts are legitimate, and they never miss jointly. The result is orbitwise and neither presumes a fixed eigenbasis for all primes nor an infinite-level chart.

## Consequences at 37

On any stratum with nonzero α-coordinate, Fermat's formula has a 3 in every period, so any two extensions can jointly cover it. On the β-line the period at order 7^j is
`gcd(3,e)·7^min(j−1,v_7(e))`.
For a degree-3 chart and a degree-7 chart this gives pairs (3,1) at j=1 and (3,7) at j≥2. The depth-three miss count is
`6/3+(42+294)/21=18`.
At every depth r≥2 it is `(7^(r−1)+5)/3`. The six order-seven directions also show why **any number** of invariant charts needs at least two degrees divisible by 3 for full coverage: exactly those charts have period 3 there, and one nontrivial period on its own cannot remove an odd cycle's last miss. Two degree-3 charts suffice on every stratum. The least total extension degree of a complete invariant bank is therefore six.

This is the finite torsion detection model, not a statement on Tate or field descent of an absolute shtuka. The archive's [two readers of one 2-adic tape](https://github.com/eliottcassidy2000/math/commit/feee95a6a891e95e2007a4ba74e7b9f001bc0e90) motivates keeping the joint miss set rather than adding the two one-chart coverage numbers.
