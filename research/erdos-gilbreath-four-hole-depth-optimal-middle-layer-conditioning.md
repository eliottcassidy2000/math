# The shortest four-hole ballot bank is not the best conditioned

For the [depth-optimal anonymous panels](https://github.com/eliottcassidy2000/math/blob/2f4889c6c76b0b88742a5f7074b5660d551af4e8/research/nemenyi-gilbreath-ballot-panels-optimal-depth-and-total-draws.md), consider just the six second binomial moments and the six unknown named pair-inclusion moments. Let q be the hit probability per targeted step, 0<q<1. The exact minimum worst-case sup-norm amplification on this middle-layer inverse, over six panels of total depth seven, is

    (6−2q)/q².

The usual ballot bank instead costs (8−2q)/q². At q=1/2, the optimum is **20**, versus **28** for the ballot bank. Both use the same total number of steps. The improvement does not concern errors coupled across moments, the full-law inverse, or actual consecutive primes.

## Exact orbit reduction

The depth lower bounds force depths 0,1,1,1,2,2. The singletons must be distinct: otherwise the six rows already repeat. Call them 2,3,4. A repeated target within a depth-two panel is a degree-one row; such a panel cannot supply one of the two missing middle-layer degrees of freedom. Thus the last two panels target two distinct pairs. Up to permuting 2,3,4, there are four possibilities:

| Depth-two targets | Number with singleton labels fixed | Exact scaled amplification q² × norm |
|---|---:|---:|
| 12,13 (both use the unmeasured singleton) | 3 | 12−6q+q² |
| 12,23 (one uses it; the pairs meet) | 6 | 6−2q |
| 12,34 (pairs disjoint) | 3 | singular |
| 23,24 (neither uses it) | 3 | 8−2q |

Both polynomial alternatives are strictly larger on 0<q<1. The ballot targets 24,34 belong to the last orbit. Thus the best conditioning under the sharp depth budget is attained exactly by the second orbit.

## Inverse calculation

Write y for the measured second moments, with subscript 0 for the untargeted panel, i for a singleton, and ij for a pair. Set s=y₀ and d_i=(s−y_i)/q for i=2,3,4. These are the total mass and the degree sums for the unknown six pair moments x_ij. Recover d₁=2s−d₂−d₃−d₄. If i or j equals 1, put y₁=s−q d₁. The two targeted pairs are read by

    x_ij = (y_ij−y_i−y_j+s)/q².

The remaining four pair moments follow from the four degrees. In the disjoint case d₁+d₂−s=x₁₂−x₃₄ already relates the two extra reads, so inversion fails. In the three nonsingular cases the four unmeasured pairs form a connected graph with one odd cycle, giving an invertible unsigned incidence system. This is the same kind of distinction between incidence and pooled counts as in the [Ferrers seam rigidity archive](https://github.com/eliottcassidy2000/math/blob/bd8d2f237d366d5ba1c156d0607363efeedac5d4/05-knowledge/results/chanpak_ferrers_seams_20261115/README.md), but here the residual graph is on four named holes.

For a reproducible row-sum check, the amplitudes after multiplying by q² are listed below in the order 12,13,23,14,24,34. They are obtained by substituting the first two measured edges into the degree equations, then taking absolute coefficients of (y₀,y₂,y₃,y₄,y_pair1,y_pair2). Coefficient signs are constant for 0<q<1. Put U=6−2q, V=6−6q+q², W=(2−q)².

| targets | scaled row sums |
|---|---|
| 12,13 | U, U, 12−6q+q², 12−10q+2q², V, V |
| 12,23 | U, 6−4q+q², 4, W, U, V |
| 23,24 | 8−2q, W, 4, W, 4, 8−6q+q² |

For example, in the optimum write a=x₁₂ and b=x₂₃. Then x₂₄=d₂−a−b, x₃₄=d₃+d₄+a−s, x₁₃=s−d₄−a−b and x₁₄=s−d₃−d₂+b. At q=1/2 the x₁₂ row is −8 y₀ +4y₃+4y₄+4y₁₂, attaining 20 under signed unit errors. An inverse of a square full-rank linear system is unique, and the largest absolute row sum is its induced sup norm. So the constants are sharp for independently perturbed input moments, not just estimates on the triangular inversion stage.
