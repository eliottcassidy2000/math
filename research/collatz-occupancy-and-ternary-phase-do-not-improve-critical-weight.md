# The occupancy bound and a ternary phase do not improve the critical reciprocal weight

[Weil's pinned note](https://github.com/eliottcassidy2000/math/blob/ea1b25bddabff528283700de2ed262c334409a43/research/weil-collatz-two-ended-barrier-removes-loglog-occupancy-loss.md) gives the critical numerator **square root of log**, as does the independent [quantitative carry note](https://github.com/eliottcassidy2000/math/blob/8c26d80f2412daf1e3027027a91a7c2bf3589ae0/research/collatz-symmetric-log-barrier-removes-iterated-log-loss.md). A full log numerator does not follow from the estimate. Here is a witness even if one adds the qualitative [ternary rotation law](https://github.com/eliottcassidy2000/math/blob/d8a44dddb4fb657a3fb23226c93aec4a016515a4/research/collatz-signed-return-bohr-test-and-ternary-mantissa.md), and keeps the table sizes in a single physical rail.

Fix 0<theta<1, eta≥0, irrational alpha, phase c, and a choice s=±1. There exist pairwise distinct positive integers m_j, all congruent to s mod 4, such that
```
m_j ≍ j^(1/theta) (log(2j))^(eta/theta)
# {j: m_j in I} ≪ L^theta/(log(2L))^eta   for every interval I of length L≥2
||log_3 m_j + j alpha − c||_(R/Z) → 0.
```
Thus they obey even the fixed-time ternary phase, not merely its Benford marginal. This is a model of bounds, not of the Collatz transition or of its quantitative signed error.

## Build the model with rank reads, one dyadic time block at a time

Let J_r=[2^r,2^(r+1))∩Z and N=2^r. Set X_r=3^(floor(log_3(N^(1/theta) (1+r)^(eta/theta)))). Rank the residues f_j={c−j alpha}, j in J_r, from zero to N−1, with rank i_j. By uniform distribution of irrational rotations the star discrepancy D_r of this consecutive block tends to zero, irrespective of its starting phase. For completeness, the normalized exponential sum at any nonzero fixed frequency h is bounded by 2/(N |1−exp(2 pi i h alpha)|), so the same uniform Weyl bound applies to each block. The rank estimate gives |i_j/N−f_j|≤D_r (enlarging the usual discrepancy by 1/N if endpoints are included).

Place the real target at X_r 3^(i_j/N+D_r), and round upward into the fixed residue class s+4(r mod H) mod 4H. Here H is a sufficiently large fixed integer chosen below. After discarding finitely many early blocks, the spacing of real targets within each block is at least a constant times X_r/N, tending to infinity since theta<1. Thus rounding keeps the points distinct within the block and preserves spacing up to a constant factor. All targets of block r lie in [X_r,10X_r] for large r, and X_(r+H)/X_r≥2^(H/theta)/3>20 for large fixed H. Hence blocks with the same residue class have disjoint ranges; different classes cannot collide. The upward phase error i_j/N+D_r−f_j before rounding is nonnegative and bounded by 2D_r. Rounding adds o(1). This gives even a one-sided lifted phase error tending to zero, without prescribing its monotonicity or decay rate.

For a height interval [B,B+L] with B≥L and large B, only O_theta,eta(1) blocks have supports intersecting it, since X_r is geometric up to fixed factors, and all those have X_r comparable to B. The spacing bound gives O(1+L B^(theta−1)/(log(2B))^eta) hits in each such block. This is O(L^theta/(log(2L))^eta). If B<L, all positive points in the interval lie below 2L. Summing N=2^r over blocks with X_r≤2L gives the same bound. Initial finite indices can be filled by unused rail values, changing constants only.

## Exact summation threshold supplied by those hypotheses alone

Specialize to eta=3/2 and theta=H_2(log_3 2). Along the model the critical weight m_j^(−theta)(log m_j)^q/(log log m_j)^p is comparable, for large j, to
```
1 / [j (log j)^(3/2−q) (log log j)^p].
```
Therefore with a square-root log numerator, convergence holds precisely for p>1; with a full log numerator the sum diverges for every fixed p. In the genuine occupancy theorem, grouping by exponential height bands gives the matching universal upper bound for q<1/2 (any p), and q=1/2 (p>1); the model shows these implications cannot be strengthened from interval capacity and qualitative phase alone. It also reaches the critical growth scale up to fixed constants at every time. For improvement one needs a condition tying the *ordered integer moves* or the rate and telescoping sign of the carry to the same height sequence. The model does not assert a Collatz counterexample.

This uses the [atlas distinction between a compatible model and a constructive rule](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/compactness-vs-construction/README.md). Ranking recovers the prescribed phase on the empirical time block, while the integer progression preserves the physical table label without supplying the arcs.
