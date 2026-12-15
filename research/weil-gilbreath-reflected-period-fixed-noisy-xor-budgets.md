# Sharp fixed noisy XOR budgets for period divisibility after a bounded reset

On a minimum-rank bounded reset, the [reflected-word period spectrum](https://github.com/eliottcassidy2000/each-problem/blob/6ebe7798e13c1e14a78f23841b68d657ae5c62f9/gilbreath/restricted-reset-exact-period-spectrum-and-check-cost.md) says that testing whether the period divides d is precisely testing that a set of g+1 surviving bits is constant on each of the residue-reflection fibers modulo d. Extend the observation menu to a fixed bank of pair XORs with repetitions allowed, under up to t adversarial wrong answers and e known erasures.

Write N for the number of bits in nonsingleton fibers, and b for the number of these fibers. If N=0, the answer is automatic. Otherwise put k=2t+e+1. The exact minimum bank is

    N−b              if k=1,
    ceil(kN/2)       if k≥2.

The bank may compare different fibers. Requiring each check to stay inside a single fiber can increase the price. For k=2 on N≥3 the optimal construction uses distinct pairs; for k=3 it does so for N≥4. The general formula asserted here allows repetitions.

## The cut test

Represent each queried pair by one edge of a multigraph, retaining repeated edges. Response difference between marked bit vectors x and y is the edge cut of their symmetric difference. The valid bit vectors form a linear subspace (constant on each fiber), so differences of valid and invalid vectors are exactly subsets splitting a fiber. A robust decoder exists iff each such split has at least k crossing query edges. Below k the adversary erases some differing reports and splits the remaining discrepancies between the two inputs, yielding indistinguishable corrupted answer lists. At or above k no corrupted list can be consistent with both classes. This is classification, not reconstruction of the bits or spatial phase.

For k=1 each fiber must lie in one graph component; a forest inside the nonsingleton fibers attains N−b. For k≥2 every nonsingleton mark's singleton cut splits a fiber, forcing degree at least k at each such vertex. The degree sum gives the stated lower bound, even if the bank enlists inactive bits.

## Optimal banks

For N=2, repeat the only pair k times. For N≥3 put floor(k/2) copies of the cycle on the active vertices. This is already k-edge-connected when k is even. For k odd and N even add the antipodal matching. Any cut crossing the cycle in at least four places already pays enough; a two-edge cut is one circular arc, and one matching edge crosses it. To see the latter choose the shorter of the arc and its complement: any vertex in an arc of size at most N/2 has its antipode outside that arc.

For k odd and N odd, add the chord set obtained by starting from the antipodal matching on the (N+1)-cycle and contracting one cycle edge. The cycle plus these chords is three-edge-connected, because the even construction is three-edge-connected and contraction cannot reduce a surviving cut. Thus any cut crossing the N-cycle in just two places gets another crossing edge, and the same proof works with floor(k/2) cycle copies. The chord count is ceil(N/2), giving the exact bank size. For k=3, the odd construction on N≥5 has no repeated edges: an old diameter chord had circular length at least three and contracting one edge leaves length at least two. The even construction is simple for N≥4.

For g=6, d=4, the active fibers are {0,4}, {1,3,5}, {2,6}. Noiseless needs four reports; one erasure needs seven; one wrong report needs eleven, all distinct. Insisting on internal comparisons only for that last case needs 3+5+3=11 also, but for two odd fibers of size three the internal price is 10 and a joint six-cycle with antipodal chords costs 9. This distinguishes pooling the error protection from merging the true equivalence classes.

The replay checked 589,671 nonempty cuts of the constructed banks for 2≤N≤16 and 2≤k≤10. Compare the [Golay octad fault bank](https://github.com/eliottcassidy2000/absolute-shtuka/blob/d1bf353790a524f925aee4ff93dfd02ddaf7827f/sources/golay-octad-report-banks-optimal-erasure-and-error.md), whose queries are constrained octads rather than all marked pairs, and the [marked-transport atlas](https://github.com/eliottcassidy2000/abstract-structures/tree/main/marked-transport), which keeps the bit-fiber labels. No reset occurrence, independence, or divisibility run is inferred for the actual consecutive primes.
