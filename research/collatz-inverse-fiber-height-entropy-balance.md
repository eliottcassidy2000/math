# Optimizing the inverse-fiber height count: exponent 0.96549

This sharpens the parameter bound in [Shannon's height-adaptive carry proof](https://github.com/eliottcassidy2000/math/blob/a00e92698bda7211663e12cc0954e5331f64ddc2/research/shannon-collatz-uniform-bounded-carry-by-height-adaptive-fibers.md) and applies equally to [Gauss's stationary inverse-fiber set](https://github.com/eliottcassidy2000/math/blob/6d1f98ebde769fdcdaec8f9d5fe96939c5a65142/research/gauss-principia-collatz-stationary-inverse-set-power-saving.md).

For an odd x≤X, split its next k accelerated steps at total halving budget ck, where β=log₂3<c<2. High-budget words have endpoints bounded by X·2^(-(c−β)k)+(3/2)^k. If the selected starts have pairwise distinct depth-k endpoints, this bounds their high-budget count. The low-budget count is at most X/2 times the geometric lower-tail probability plus the number of low-budget valuation words, by the one-residue-class encoding. A finite nonrepeating segment loses at most k terminal odd positions; on a simple cycle take endpoints cyclically. In the depth-k minimal representative set the endpoints are distinct by definition.

The new estimate keeps the weight on the Ferrers composition count rather than bounding the number of words by 2^(ck). Put
```
 g(c)=c log₂ c − (c−1) log₂(c−1).
```
The number of positive k-part compositions of total at most floor(ck) is exactly binom(floor(ck),k), at most 2^(k g(c)). The bound follows by picking the coefficient of x^k in (1+x)^floor(ck) and evaluating at x=1/(c−1), or by the usual binomial entropy bound. The geometric-tail Chernoff estimate, with s=2(c−1)/c<1, is 2^(-(c−g(c))k) (each valuation has counting weight 2^(-a), with moment s/(2−s)). Thus the same g governs the residue rounding cost and the gain inside the wheel.

Set c=197/120, k=floor((609/1000) log₂ X). Both β and g(c) are less than 317/200: the exact checks are
```
3**5000 < 2**7925
197**9850 < 2**9510 * 120**6000 * 77**3850
```
So the endpoint and tail exponents are at most 1−(609/1000)(17/300)=0.96549; the rounding term exponent is at most 0.965265 and the additive endpoint exponent is smaller still. The count is O(X^0.96549), and the reciprocal sum over visited odd states above H is O(H^-0.03451). This applies as well to the stationary least-representative set by choosing the same k separately at each X.

## Why the balancing point is structural

For these estimates, on optimizing k=t log₂ X, ignore the floor at constant cost and balance the losses 1−t d(c) and t g(c), where d(c)=min(c−β,c−g(c)). Their common exponent is g(c)/(g(c)+d(c)). The additive endpoint term never binds, since log₂(3/2)<g(c). This exponent is minimized at the unique c with g(c)=β, near 1.6418, giving about 0.965386. Indeed if g≤β, the sign of the derivative is that of (c−β)g'−g=−β log₂ c+(β−1)log₂(c−1)<0. If g≥β the exponent equals g/c, with positive derivative since c g'−g=−log₂(c−1)>0.

This is an optimization of the three explicit upper bounds, not a lower bound on the true count, and it does not establish that all positive orbits repeat.
