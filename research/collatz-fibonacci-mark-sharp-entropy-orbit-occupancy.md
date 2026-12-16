# Fibonacci seam persistence forces stronger sparsity in one Collatz orbit

Write T_e(n)=n/2 for even n and (3n+e)/2 for odd n, e=±1. Work in the **4n+e table chart**, in which [persistent mod-three seams](https://github.com/eliottcassidy2000/math/blob/dc87aebfd97b84139451de9317cf4791fabf5400/research/ramanujan_collatz_mod3_persistent_golden_language.md) require all completed odd-block distances to be odd. Do not substitute the reflected 4n−e chart; there a common mod-three odd-to-odd seam requires an even halving exponent and is already stepwise contracting.

For a nonrepeating orbit with the persistent mark, every translated height interval of length L contains
```
O(L^theta_F / sqrt(log(2L))),
alpha = log_3 2,
theta_F = ((1+alpha)/2) H_2(2alpha/(1+alpha)) = 0.6291274359...
```
orbit vertices on the marked tail. The constant is uniform in the orbit and interval location. The same statement holds for a primitive cycle carrying the mark all around. This strengthens, *under the persistent-mark restriction*, the [general one-orbit exponent](https://github.com/eliottcassidy2000/math/blob/f424d5cdf976e4ae06a9d949f4a7812c0aaeab7d/research/collatz-recursive-occupancy-entropy-threshold.md) 0.949956 and differs from the 0.69424 Fibonacci count of indefinite starting heights. No nonrepeating marked orbit is constructed or ruled out.

## Count only the high-odd words that can escape the height budget

Internal zero gaps between ones are even, so a word is tiled by 1 and 00, possibly with one pending zero at each end. A length-k word with o ones thus comes from at most four choices of boundary correction, followed by
```
binom(o+a,o),  with  a=(k−o−boundary correction)/2.
```
A word with no ones does not matter for the high tail. Modulo 2^k each word occupies a single address by the [parity cylinder bijection](https://websites.umich.edu/~lagarias/doc/bernstein.pdf); hence for k=floor(log_2 L) each word has at most three representatives in the interval. Fix a constant d. For o>=alpha k−d, the ratio on replacing o by o+2 at fixed boundary correction is
```
(o+a+1)*a/((o+1)*(o+2)).
```
It is eventually bounded strictly below one uniformly on the high tail: at its start the limit is (1−alpha²)/(4alpha²)<1, and decreasing a and increasing the two denominator factors cannot cause a larger ratio (the numerator (o+a+1)a decreases). Stirling bounds the largest term by O(2^(k theta_F)/sqrt(k)). Thus this entire high cohort costs O_d(L^theta_F/sqrt(log(2L))).

## Feed low cohorts back into the same marked orbit

For an exact low count o, T_e^k has slope lambda=3^o/2^k and its affine carry in absolute value is at most (3/2)^k, independently of the address. All destinations for that cohort lie in one translated interval of length at most
```
lambda L + 2(3/2)^k + 2.
```
The map is injective on the marked orbit, which is closed under further steps, so charge these destinations to the same uniform interval capacity, not to all integers there. Index exact o below alpha k−d by j≥0; the interval lengths are at most 3^(−d−j)L+O(L^gamma), gamma=log_2(3/2). Choose gamma<eta<1. Cohorts with linear term <=L^eta contribute at most O(log L) times capacity at O(L^eta), negligible relative to the proposed bound by induction. For the rest the logarithmic denominators are comparable and the induced capacity ratios sum to at most a constant times sum_(j>=0)(2·3^(−d−j))^theta_F. Take d large enough to make that sum less than 1/2. The high cohort pays the remaining cost with a larger constant. Rounding shorter lengths upward does not affect the induction, and the bounds do not depend on the original interval position.

By the [summable signed table-product drift](https://github.com/eliottcassidy2000/math/blob/443c6f280fd9e2716fa8c550fa14a19dcd9f0d61/research/collatz-moving-table-label-summable-drift.md), on a fixed nonrepeating marked tail the bare multiplier is comparable to its height. The marked orbit therefore has multiplier larger than j^beta at a density-one set of times for every beta<1/theta_F=1.589503..., with a logarithmic gain at the critical power: it exceeds j^(1/theta_F)(log j)^z for any z<1/(2theta_F) at density-one times. Indeed the exceptions through N occupy an interval of that terminal size and the proven capacity makes their count o(N).

## A one-cutoff version with occasional broken seams

If each k-window of a forward-invariant injective tail contains at most delta·k internal zero gaps of odd length between ones, the same proof gives the exponent theta_F+H_2(delta) whenever 0<delta<1/2 and that exponent is below 1. To see this, specify the positions among the o−1 internal gaps whose length is odd (there are at most sum_(b<=delta k) binom(k,b) choices). Remove one zero per specified gap and the at most two unmatched end zeros. For each exact o,a the original gap lengths are determined by the positions and the resulting tiled word; the binomial term for that shortened word is no larger than when no interior zeros are removed. The extra factor is O(2^(k H_2(delta))) and the original Stirling denominator remains. The sliding-window hypothesis is necessary for feeding the shorter endpoint intervals back into a tail with the same word counting; a density statement only from the initial seed is not used.

This uses the [same-address descent register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/same-address-descent/README.md): the capacity gain comes from enforcing the mark on actual forward endpoints. Neither an arbitrarily long legal tile word, nor faster required escape, is a proof of Collatz.


## Symmetric checkpoint barriers remove the remaining logarithmic losses

In fact, both the unrestricted orbit and the persistently marked one satisfy the stronger bounds
```
O(L^theta        / (log(2L))^(3/2)),   theta=H₂(alpha),      arbitrary orbit;
O(L^theta_F      / (log(2L))^(3/2)),                         marked orbit.
```
This refines the [two-sided first-crossing bound](https://github.com/eliottcassidy2000/math/blob/6b095eec591b2c751c786e2664c1f5c84379193f/research/collatz-two-sided-ballot-occupancy-refinement.md) by choosing the barrier symmetrically in time and estimating logarithmic-boundary survival directly, not by replacing it with a constant of order log k. The persistent-mark pure-power gain was also reached independently [in this parallel calculation](https://github.com/eliottcassidy2000/math/blob/312024453a59e239b2c867f51d0d05c1ca28d3e8/research/ramanujan_collatz_persistent_table_orbit_entropy_0629.md).

**Logarithmic ballot lemma.** For iid mean-zero, bounded, nondegenerate increments of a random walk W, starting at x≥0, the probability of staying above −g(j), g(j)=c log(1+j), through n is O_c((1+x)/sqrt(n)). Here is an elementary proof for this case, related to the general [moving-boundary first-passage theorem](https://arxiv.org/abs/1801.04136). The flat-barrier bound from the earlier occupancy proof gives the coarse estimate O((1+x+g(j))/sqrt(j)) through j. Stop Y_j=x+W_j+g(j) at its first negative value tau, which is bounded below by minus the increment bound at crossing. By the martingale identity stopped at tau∧m,
```
E[Y_m ; tau>m] <= x + O(1) + sum_(j<=m) (g(j)−g(j−1)) P(tau>=j) = O_c(1+x).
```
The series converges uniformly after dividing by 1+x: its terms are bounded by a constant times (1+x+log j)/j^(3/2). On the final half of the run, the extra boundary drop g(n)−g(floor(n/2)) is bounded. Condition at floor(n/2) and apply the flat estimate again from that random height, then use the displayed moment estimate. The same proof works for negated increments and for a fixed extra initial buffer. Strict versus weak survival is handled by bounding with a one-unit larger buffer.

**Symmetric charge.** At each prefix t≤k charge the first crossing below
```
−d − c log_3(1+min(t,k−t)),
```
where c is fixed with c theta_F>1 (for example c=2). Group by actual t and exact odd count, so injectivity is still only used at fixed time. The total normalized induction charge is bounded by a constant times
```
3^(−d theta_*) · sum_(t=1)^k (1+min(t,k−t))^(−c theta_*)
               · sum_(j>=0) 3^(−j theta_*),
```
where theta_* is theta or theta_F. This is summable uniformly in k from **both ends**. The small intervals of lengths O(L^eta) are negligible even after O(k²) cohorts, as in the fixed-time induction above; the carry is bounded by O((3/2)^k).

**The surviving words.** In the unrestricted case tilt by Bernoulli(alpha), split into three blocks, and fix the terminal surplus s>−d. The first block survives a logarithmic boundary from a constant buffer; read backward, the last block survives one from buffer d+s+O(1). The middle block pays its largest binomial atom. This gives O((1+d+s)/k^(3/2)) for the three constraints together. The exponential inverse-likelihood weight rho^s, rho=(1−alpha)/alpha<1, sums this over all endpoints at bounded first-moment cost.

In the Fibonacci case fix the at-most-two orphan zeros and remove them, altering surplus by O(1) and shifting boundary times by at most two. If the remaining bit length is k' and odd count is o, there are N=(k'+o)/2 tiles. Use an iid tilt with monomer probability p=2alpha/(1+alpha). A monomer gives surplus increment 1−alpha and a dimer gives −2alpha, with mean zero. At tile boundaries, bit time is between tile time and twice tile time, so the logarithmic ballot lemma still bounds both outer thirds; reverse from the fixed final surplus for the last third. The prescribed endpoint in the middle fixes its monomer count and costs O(k^(-1/2)). Writing s'=o−alpha k', the exact inverse likelihood is 2^(theta_F k')·(sqrt(1−p)/p)^(s'), with sqrt(1−p)/p<1. Summation again costs O(2^(theta_F k)/k^(3/2)). For each endpoint N is fixed, so the three independent blocks on which the probability estimate is taken have specified lengths. This gives the claimed bound before the same-orbit induction.

On a fixed nonrepeating orbit the critical reciprocal multiplier sum therefore converges in each regime, and at beta=1/theta_* the density-one multiplier can carry any logarithmic power strictly less than 3/(2theta_*). This remains a necessary condition for escape, not a proof of convergence.

## A fixed number of broken seams, with finite lookahead

For any fixed integer B≥0, call a height eligible at length L if its next D(L)=ceil(C(log(2+L))²) shortcut steps contain at most B completed internal gaps between ones with an odd number of zeros. For sufficiently large absolute C, the same-orbit bound for eligible heights in any translated interval of length L is
```
O_B(L^theta_F (log(2L))^(B−3/2)).
```
In particular one broken seam already allows O(L^theta_F/sqrt(log L)), improving the logarithm in the [finite-lookahead one-cutoff estimate](https://github.com/eliottcassidy2000/math/blob/74371fcc327741b60ddc49af162c073c290ab928/research/collatz-golden-seam-critical-occupancy-with-finite-lookahead.md). This counts eligible starting heights on separate portions of a single orbit, without a permanent mark.

For an uncharged word simply remove one zero from each offending internal gap and at most one orphan zero from either end. The resulting genuine tile word is of length k−O_B(1). Deleting zeros increases every later surplus by alpha per zero, so it preserves the lower-barrier condition with only a bounded change in its initial buffer and endpoint. For the symmetric clock, a position and its distance to either end each change by at most B+2; changing log(1+min distance) by this much costs at most a constant depending on B. In a reconstructed word there are O_B(k^B) ways to choose the offending gaps, and putting the extra zero back in a chosen zero gap gives no additional choice. Apply the same terminal tilt and two surviving blocks to the genuine tile word. Its inverse weights differ by bounded factors after deleting O_B(1) zeros, and its terminal surplus is bounded below by −d−O_B(1), still allowing the summable terminal weight. This gives the k^B penalty to the count, not a restart of the ballot argument at each broken mark.

In the charging induction, a destination at time t≤k remains eligible with lookahead at least D(L)−k, since restricting to a subwindow cannot create a new completed bad gap. Every smaller interval used above has length L'≤c₀ L for a fixed c₀<1, once L is large and d is fixed. Choosing C so that D(L)−D(c₀ L)≥k for all large L makes the new lookahead adequate. Use the same induction with capacity function L^theta_F (log(2L))^(B−3/2); the log ratios on the non-negligible cohorts stay bounded, whether the exponent is positive or negative. For a finite nonrepeating block one may count only states with enough forward steps still in that block to supply D(L), so the argument remains valid without assuming unspecified future labels.
