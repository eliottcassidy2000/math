# Two greedy waits extend the first defect facet to 7/48

[Littlewood's first-facet theorem](https://github.com/eliottcassidy2000/math/blob/5738bdcd804371be4abc50d027cf5b540a5ba272/research/littlewood-gilbreath-alternating-wheel-first-defect-edge-marked-limit.md) gives the exact limiting reward 1/2+2δ for an allowed δ≤1/12 half-gap defects per eligible site. Pairing successive greedy waits, rather than inserting only inside a change-of-color gap, extends the proved interval to **δ≤7/48**. This is a lower bound on where the slope-two facet ends, not an assertion that it ends there.

## One block, fixed endpoints and phase

Use vertex colors mod 4. Begin at a selected color c just before the target gap bit 0 (same color), so the next two clean bits are 0,1. If the two greedy waits skip A and B eligible sites respectively, the complete source word for this block is
```
c  (1−c)^A  c^(B+1)  (1−c).
```
The greedily selected vertices are the first c, the first c of the middle c-run, and the final 1−c. Littlewood's insertions inside the second wait allow E₀=floor(B/2) independent defects with two extra selected gaps per defect.

Instead, keep a of the initial opposite-color run and b of the subsequent c-run, plus the two endpoints. If a≥1 is odd and b≥2 is even, this retains a+b+1=2+2E gaps, with E=(a+b−1)/2. Its three actual color changes are at positions 1, a+1 and a+b+1. The last two are even and the first is odd. The alternating target expects E+1 changes at the even positions, so the number of mismatches is E+1+3−2·2=E. The block's final endpoint and next phase are unchanged.

When B≥1 choose a as large an odd number ≤A as convenient and b as large an even number ≤B+1. The available E values extend consecutively beyond the previous floor(B/2): if B is odd the gain is ceil(A/2), and if B≥2 is even the gain is max(0,ceil(A/2)−1). B=0 gives no gain. Smaller capacities are obtained by reducing a in steps of two and using the previous single-wait insertions when needed. Partition the greedy scan into disjoint pairs of waits starting at a same-color demand. Their endpoints and phases coincide with those of the old scan, so choices concatenate.

## Fair-color calculation and wheel transfer

In a fair independent color stream, A and B are independent geometric failure counts with Pr(A≥j)=2^(−j). Thus E floor(B/2)=1/3. The expected gain is
```
Pr(B odd) E ceil(A/2)
 + Pr(B even and B≥2) E max(0,ceil(A/2)−1)
 = (1/3)(2/3) + (1/6)(1/6) = 1/4.
```
The capacity per two-wait block is therefore 7/12. Mean block length is four eligible sites, so the capacity per eligible site is 7/48. The local witness 10110 illustrates the added option: clean greedy uses 110, and retaining all five vertices gives one defect, though neither individual greedy wait permits insertion.

To transfer the rate, use the same fixed-window order of limits as Littlewood. Count only complete two-wait blocks internal to a translated window of integer length floor(λ/ρ_y), minimize over the four entering phases, and discard incomplete endpoints. The count is at most the candidate count, which has bounded second moment at fixed λ under the marked Poisson limit. Its fair-color internal rate tends to 7/48 as λ grows by the renewal law, for each entering phase and therefore for their minimum. Averaging translations on the fixed wheel provides a recurring scan with at least that supply. Take y→∞ first at fixed λ, then λ→∞. Use any portion of the supplied insertions, giving density 1/2+2δ through δ=7/48 by a left limit. The two-deletion repair gives the matching upper bound at every such δ.

This extends the provably linear part of the growing-wheel tradeoff even when a rational-price algorithm for the whole frontier is available. It does not show that consecutive primes attain the wheel constructions or that the Gilbreath wall stays one.
