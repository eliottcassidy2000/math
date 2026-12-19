# Exact first-crossing scale and local mass of exceptional phase roots

Fix the bias magnitude u and starts R<s of the [one-free-tail cross-sign family](https://github.com/eliottcassidy2000/math/blob/a0249c43dd1d0339e828bef311a3baa7afed5200/research/gilbreath-exceptional-cross-sign-collision-exact-log-gauge.md). Write H_0(a)=(1+u a^(2^R))(1−u a^(2^s)), with first crossing H_0(a_0)=1 and d=−H_0'(a_0)>0. The synthetic equality set E of this family has the following local refinement. As η→0,
```
Hausdorff_h(E ∩ [a_0,a_0+η]) ≍ 1/log(1/η),   h(t)=1/log(1/t).
```
Moreover the entire group whose first free 1 is at r has a simple first local root and
```
a_w−a_0 = (u²/d) a_0^(2^r) [1+O(2^r a_0^(2^r))],
```
uniformly over all subsequent bits as r→∞. All constants below may depend on the fixed starts and bias.

Take a fixed small interval I=[a_0,b] with strictly negative H_0' and b<1. For a tail whose first 1 is at r, put N=2^r, B=a_0^N. At a_0, the ratio is 1+u² B+O(B²), since all later factor exponents are at least 2N. On the interval up to a_0+C B, every derivative perturbation from the tail is O(NB): the first factor gives O(NB), and the derivatives of the rest are bounded by the sum of C·2^j(a_0+C B)^(2^j−1) for j>r. These bounds use NB→0. For a sufficiently large fixed C the perturbed ratio is below 1 at the endpoint, so the mean value theorem gives the displayed expansion. Uniform C¹ convergence on I gives strict monotonicity there for all tails with sufficiently late first 1. Conversely, any root sufficiently close to a_0 must have a late first 1: an earlier first 1 forces a fixed factor >1 at a_0 and uniformly in some right neighborhood, because all extra factors are ≥1. The numerator-ray family has no roots.

For k large, restrict to tails zero at all sites <k. Their roots make a compact cylinder containing a_0. All such roots are within O(a_0^(2^k)); and the preceding root estimate shows that this cylinder contains every sufficiently near root whose first 1 is at or beyond k. Its h-measure is comparable to 2^(-k), with constants uniform in k. Upper bound: for m≥k there are 2^(m−k) possible prefixes through site m−1; uniform simple-root control and the omitted-factor bound place their roots in intervals of length O(b^(2^m)). Lower bound: use independent fair tail bits, starting at k. Distinct tails first differing at r have a common incoming occupied rank j≤r and their first new factor amplitude is u^(2^j); their remaining differences are smaller by O(b^(2^r)) relative to that term. Thus their ratio difference throughout I is at least exp(−C'2^r) (the common positive H_0 prefactor stays bounded below), and the uniform upper derivative bound gives the same root separation with an adjusted constant independent of k. A sufficiently small interval of diameter t meets at most one depth-m cylinder at the separation scale and has measure at most 2^(k−m)≪2^k h(t), giving the required lower bound. The isolated root a_0 itself has zero gauge measure.

Finally, the expansion sandwiches the roots within η between two zero-prefix cylinders whose indices differ by at most a bounded number, each of size k=log₂ log(1/η)+O(1). Their gauge bounds prove the claim. This quantifies concentration at the first synthetic collision, not actual primes.
