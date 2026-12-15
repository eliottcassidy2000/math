# The block-parity spill bound has an exact 4k-phase reflection

For m blocks of length k≥2, write N=mk, D=N−3k, d=floor(D/2), and M=4k. The [rectangular moment lower bound](https://github.com/eliottcassidy2000/math/blob/4b6fd3d6fc342113db9cd3115d9bee5952972a27/research/scalar-character-block-parity-spill-rectangular-moment-rank.md) has an exact reflection formula at *every* k, extending the [eight-phase result for pairs](https://github.com/eliottcassidy2000/math/blob/b482212d2de481d81fdf03bf2e4645f7c106546f/research/scalar-bent-spill-rectangular-rank-binomial-clock.md). Its relative error from 2^N/4 is exponentially small, not merely O(N^(−1/2)).

Let T_N(r,M) count all length-N words with weight r modulo M. If D is even define c_r for 0≤r≤k by c_0=c_k=1 and c_r=2 otherwise. If D is odd use c_r=2 for 0≤r<k. The exact rectangular lower bound is
```
L = (1/2) Σ_r c_r T_N(d−r,4k).
```
In particular |L−2^N/4| ≤ (2^N/4)(4k−1)cos(π/(4k))^N.

## Reflection supplies the other half exactly

The preceding coefficient formula is a lower-half sum over the progressions d−r−4ku, u≥0, with the displayed weights c_r. Under binomial reflection i↦N−i, an index with residue d−r maps to residue d−r', where r'=k−r for even D and r'=k−1−r for odd D. Indeed i+i'=N, while 2d=N−3k in the even case and N−3k−1 in the odd case. The weights c_r equal c_(r'). In each progression the first term above d is d−r+4k≥d+3k, whereas every reflected lower-half term is above d. Thus the binomial sum over all these progressions is exactly twice the truncated one. No central index is double counted. The Mth-root filter estimates each T_N by 2^N/M with relative error at most (M−1)cos(π/M)^N. Since Σ c_r=2k, this gives the stated inequality.

## Quantified next-digit optimum

The elementary lift 2^kΣ y_i from the earlier result has a spill when the active-block count is 2 mod 4. Write α=2^(−k). Its absolute error from 2^N/4 is at most
```
(2^N/4) [(1−2α)^m + 2(1−2α+2α²)^(m/2)]
```
by the fourth-root filter on the binomial count. Combining the two bounds places the minimum next-digit spill within exponentially small relative error of a quarter of all marks, for every fixed k. This strengthens the convergence rate but does not determine exact support on later digits.

The point of the reflection is that the two parity cases use different weight windows; keeping them paired avoids the artificial central-binomial error from approximating each progression independently.
