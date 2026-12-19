# Sharp leading constant for free split-norm Pollock moments

In the [marked free-norm model](https://github.com/eliottcassidy2000/abstract-structures/blob/8771a1cd9a6878b7c3e9c1eb214d16b31bf75cd0/concepts/pollock-local-vs-global/shared-target-free-norm-all-moments.md), at any fixed split p≥5, including 7 and 19, draw h,a,x,y independently uniform modulo p^k and set V=a(19a²−8ha+h²−xy). Let D_k(h,v)=p^k Pr(V=v|h), measured against uniform (h,v). The sharp split analogue of the [linear ramified and inert constants](https://github.com/eliottcassidy2000/math/blob/659d48c5f24eeadc093fd87f4c0f2a55c6917dab/research/pollock-ramified-three-exact-density-slope-and-moment-constant.md) is
```
lim_{r→∞} sup_k ||D_k||_r / r² = 4(1−1/p)² / [5 e² (log p)²].
```
The dominant joint stratum has discrepancy valuation four times the shared-sum valuation, rather than equal valuations. The pointwise peak at depth k is (1−1/p)² k²/3 + O_p(k).

## Uniform density shape

Put m=min(v_p(h),k), n=min(v_p(v),k). At a center with valuation s≤n and s<k, write a=p^s z with z a unit. The required product xy modulo p^(k−s), after multiplying by the unit z, is
```
19 p^(2s)z³ − 8p^s h z² + h² z − v/p^s.
```
Its coefficient content, truncated at k−s, differs from min(2s,2m,n−s) by at most one (only p=19 can cause that one-unit shift). The term s+m cannot lower the minimum. A zero input can be taken as the zero integer knowing that the valuation of the required product is capped by k−s.

The expected excess valuation above the content on unit z is O_p(1), uniformly in the coefficients, using this elementary interpolation bound: a primitive polynomial of degree at most three can have zeros modulo p^j in at most three residue classes modulo p^ceil(j/3). Four such classes would give four evaluation points with each pairwise difference of valuation less than ceil(j/3). Each Lagrange denominator, a product of three differences, then has valuation strictly below j. If all evaluations were divisible by p^j, each interpolated coefficient would be divisible by p, contrary to primitivity. Thus the probability tail of the excess is summable, even at a double or triple residual root.

The product law assigns normalized mass (1−1/p)(min(v_p(xy),k−s)+1)+O(1), and the center layer has weight (1−1/p)p^(−s), canceling the p^s scale factor. The a=0 atom contributes at most one to normalized density. Thus, uniformly in h,v,k,
```
D_k(h,v) = (1−1/p)² Φ(m,n) + O_p(n+1),

Φ(m,n) = ∫_0^n min(2s,2m,n−s) ds
       = n²/3            for n≤3m,
       = 2mn−3m²         for n≥3m.
```
Replacing the sum by the integral costs O(n+1), since the integrand is piecewise linear of bounded slopes. This also gives the pointwise peak: n≤k, and m=n=k attains Φ=k²/3.

## Optimizing the moment, rather than the pointwise peak

Set S=m+n. At fixed S, write x=m/S. For x≥1/4 the coefficient Φ/S² is (1−x)²/3, at most 3/16. For 0≤x≤1/4 it is 2x−5x², attaining the larger maximum 1/5 at x=1/5. Uniform m,n are independent truncated geometric valuations. Their sum has tail at most C_p(j+1)p^(−j), uniformly in k; a gamma integral or Stirling therefore gives limsup_r sup_k ||S||_(2r)/r ≤ 2/(e log p). The O_p(n+1) term contributes at most O_p(r). This proves the upper coefficient.

For the matching lower coefficient, take S close to 2r/log p, m close to S/5 and n=S−m, with k>n. The joint stratum of exact valuations has probability (1−1/p)² p^(−S), and every point in it has density (1−1/p)² S²/5+O_p(S) by the uniform shape. Its contribution after taking the rth root reaches the displayed coefficient. The split norm's second valuation delay matters, but the most efficient rare fiber does not spend its valuation budget equally on the two observed coordinates.

This treats congruence sampling with the two norm marks retained. It is not a count of exact integer representations or an implication for Pollock coverage.
