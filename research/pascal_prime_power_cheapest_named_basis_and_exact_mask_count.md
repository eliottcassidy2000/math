# The exact cheapest Pascal basis and number of minimal masks at prime powers

**PROVED for supplied Pascal reports.** Extend the [binary weighted-basis repair](https://github.com/eliottcassidy2000/math/blob/a1e39c3a0e416278cc7a768f24a7ed0aaf67ce42/research/gilbreath-pascal-linear-time-weighted-basis-and-complement-repair.md) and [binary full-rank mask enumeration](https://github.com/eliottcassidy2000/math/blob/c7a31409a5ef14b5af76c2fa4190047d6a8138e8/research/gilbreath_pascal_full_rank_mask_reliability_20261215.md) to all prime-power Pascal boards. Use the same digit fibers as in the [odd-prime decoder](https://github.com/eliottcassidy2000/math/blob/302bb7ac5d60abfb0afc06ac5b677c94cad92ab2/research/pascal_prime_power_board_complement_and_exact_weighted_decoder.md).

For M=pH, H a power of p, write the target prefix width r=qH+t, 0<=t<H and 0<=r<M. Let k_i count how many distinct high-digit evaluations are supplied in fiber i, where the lower-digit tuple i is fixed. Define T={i:k_i>=q+1}. Then the exact restriction rank is
```
rank_r = Σ_i min(k_i,q) + rank_t(T)
```
with the smaller rank evaluated on the H-board. Cases r=0 and r=M have the zero and full-coordinate interpretations respectively. Repeated copies of the same evaluation do not raise rank.

**Why.** Each fiber is a free univariate polynomial of degree <q plus a degree-q basis polynomial times h_i. The possible h form C_t. With k_i<=q, arbitrary values at those k_i points can be interpolated by the lower coefficients for *every* h_i. The dimension of the image from the lower coefficients alone is min(k_i,q). If k_i>=q+1, quotienting that image leaves precisely one new coordinate, the leading coefficient h_i: polynomial evaluations at distinct p-digit nodes have full Vandermonde rank. No fiber can contribute more than one such coordinate. The quotient image across all fibers is therefore exactly punctured C_t on T. This proves the rank formula.

## Cheapest repair or basis

Assign nonnegative prices to all evaluations, zero to existing reads and infinity to unavailable ones. In each fiber buy its q cheapest reads. If a fiber cannot supply q, reconstruction is impossible. Then use its (q+1)st cheapest price as the price of its lower-digit coordinate and buy a cheapest width-t basis recursively. The total cost is the sum of the mandatory prices plus the recursively optimized cost.

Indeed full rank requires k_i>=q in every fiber and T full rank at the smaller width. Any nonnegative-cost optimum can be taken to be a basis: delete dependent reads. The rank formula then makes each k_i exactly q or q+1, with the doubled-as-needed fibers forming a smaller basis. For fixed choice of those fibers the cheapest local sets are simply their cheapest q or q+1 reads, respectively. Thus the two stages decouple. For fixed p the recursion is linear in M after local costs have been collected and sorted; otherwise local sorting gives O(M log p) operations. This prices selecting supplied carrier observations, not acquiring new ties.

## Number of bases

If B(M,r) is the number of full-rank masks of size r, then
```
B(M,r) = binom(p,q)^(H−t) · binom(p,q+1)^t · B(H,t),
B(M,0)=B(M,M)=1.
```
There are H−t fibers that contribute q readings, and t that contribute q+1. Any choice of the correct count within one fiber works, independently of the actual labels of the chosen high digits. For example M=27, r=12 gives q=1,t=3,H=9 and B(27,12)=3^9 B(9,3)=3^12=531441. At width M−1 every one-row omission works, consistent with the same-label complement. Exhaustive finite checks: 576 successful minimal masks and 580 weighted price tests at p=2,3,5,7.

**Boundary.** This is the odd-prime **Pascal** matroid. Signed Gilbreath tie stencils reduce automatically to this matroid only at p=2. No prime tie frequencies, odd-prime signed rigidity, or wall proof are inferred.
