# The leading two-separator feedback gain after an active tie is exact

Let r grow through even values, take the local derivative limit first, and write C=4/π² and M=C(log log r)². For any fixed named active bank of size r, conditional on the tie, the expected optimal raw increment from two sequential inactive reads is at most
```
(1+4C+o(1)) M.
```
For consecutive active names equality holds to leading order by [Gauss's aligned-block construction](https://github.com/eliottcassidy2000/math/blob/49487c8a5c943b52e71b198b399d3fb22d91424c/research/gauss-staircase-two-separators-feedback-beats-batch.md). Thus the asymptotic ratio to the [best simultaneous batch](https://github.com/eliottcassidy2000/math/blob/4042c6e51fd16354d0c840ae2d77bc9b6f78fdc7/research/lagrange-staircase-balanced-simultaneous-separators-trace.md) is exactly (1+4C)/2. This is conditional raw score; the unconditional TV slope additionally has half the tie probability as a factor.

## Uniform scan and three geometries

Put b_j(a)=sqrt(C)/(a−j) and v_j=sum_A x_a b_j(a). The [one-separator scan](https://github.com/eliottcassidy2000/math/blob/90cab82e75a91cd3fffc2f928e3f7a9fcb8404ba/research/lagrange-staircase-balanced-last-read-loglog-separator.md) gives ||v||∞²≤(1+o(1))M except on a superpolynomially small subset of ties: truncate around every named candidate at (log r)(log log r)^4, bound the near part by absolute harmonic mass, and apply the signed subgaussian bound to the discarded part. Candidates farther than r² from every active name have negligible value; the others number O(r³), regardless of the bank diameter. Use a discarded-part threshold tending to zero, e.g. 1/log log r, for the union bound after conditioning. The deterministic full bound ||v||∞=O(log r) makes the exceptional contribution negligible by the two-read contraction bound.

Normalize v by its observed maximum absolute value on the tie, treating the all-zero case separately. Let i be the first separator and j,k the best second sites after +,− respectively. Set x_a=0 on omitted active lattice sites. For candidate l, put U_pq=sum x_a b_p(a)b_q(a). The branch average after z=± is
```
max(v_i², |v_l² − z sum_a x_a(v_i b_l(a)−v_l b_i(a))²|).
```
The following bounds are divided by the square of the observed maximum, so all |v|≤1.

Classify a second site as near if its distance from i is at most D, with D tending to infinity so slowly that log D=o(log log r). This classification can be implemented without a lower bound on the observed maximum: normalize instead by the deterministic high-probability scan cap (1+o(1))sqrt(M). On the near side v_l−v_i=o(1) uniformly, since the unsigned difference of two reciprocal columns has l¹ norm O(log(2+|i−l|)) on the full lattice. On the far side U_il=o(1) uniformly, since the sum of absolute overlap is O(log(2+|i−l|)/|i−l|). The near estimates are from the two harmonic neighborhoods plus a summable difference tail; the far estimate uses those same neighborhoods and an inverse-square tail. All below allow uniform additive o(1).

* **Both near.** Write w_l=(b_l−b_i)² on the full active lattice and Q_l=sum x w_l. The branch average is at most 1+(-z Q_l)_+: for |Q_l|≤2, max(1,|1−zQ_l|)=1+(-zQ_l)_+. If either bonus is zero the overall average is at most 2. Otherwise it is at most 1+(1/2)||w_j−w_k||₁=3−sum min(w_j,w_k), as each weight has mass 2.
* **One near.** By simultaneous sign reversal let the near branch have z=+. The far branch is at most 2+U_ii because |v_k²(1+U_ii)+v_i² U_kk|≤2+U_ii. If the near bonus is zero the overall is at most 2; otherwise it is at most (3+||b_i²−w_j||₁)/2=3−sum min(b_i²,w_j).
* **Both far.** Each branch is at most 2−z U_ii; hence their average is at most 2.

## Exact overlap minimum

Translate i to 0. If both near candidates are on the same side, the active site at distance 1 on that side alone contributes at least C to the shared weight. If they are on opposite sides at distances 2m and 2n, the two active sites at ±1 contribute at least
```
C [(2m/(2m+1))²+(2n/(2n+1))²].
```
If either m or n exceeds 1, this exceeds 2−4C, since C(16/25+4/9)>2−4C. Otherwise the candidates are exactly −2,+2; the overlap is 2−4C, by comparing their squared differences separately on each half-lattice and telescoping the reciprocal cross term as in Gauss's proof. If the candidate sites coincide, their overlap is 2. For the one-near case the two closest active sites give overlap at least C(1+4/9)>2−4C with b_i². All three geometries therefore have raw score at most 1+4C+o(1) in units M.

The proof uses the full named lattice for weight overlap, even when active sites are omitted; setting their sign to zero is what keeps the comparison valid. This closes the leading tied two-separator staircase problem, not the unrestricted growing feedback problem or a claim about prime adjacency.
