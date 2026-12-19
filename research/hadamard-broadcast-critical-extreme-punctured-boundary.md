# A punctured constant boundary realizes a parabolic tilt exponent

The [binary full-boundary discriminant](https://github.com/eliottcassidy2000/math/blob/5a7868ccfe7b1331b23d23c2551b6427c553a886/research/riemann-broadcast-binary-extreme-fields-discriminant.md) determines the exact extremal fields. Its equality case has an explicit transcript that makes the next read decay more slowly than the unconditioned channel. Let λ=1−p−q>0, λ²=4pq, and let v be one named leaf of a binary tree of depth n. Observe **all other leaves** at their same extreme value, 1 when p<q, 0 when p>q. Then the conditional next-read total variation between fixed root states is
```
Θ_K(2^(−n) n^(−2))         if p≠q.
```
This is a single extremely rare transcript, not a fast detection policy. At the symmetric equality p=q=1/4, the analogous constant-boundary witness has order 2^(−n) n^(−3/2).

## Equality and the parabolic orbit

Write g(x)=log((q+(1−q)e^x)/(1−p+pe^x)). The log-likelihood field with a full constant boundary at depth h is X_h, with X_(h+1)=f(X_h), f=2g. The extremal iteration starts at +∞ or −∞ according to the chosen endpoint, and is finite for h≥1. In the asymmetric equality case it approaches x_* = log(q/p), because the positive fixed-point polynomial in sqrt-odds is (s−1)p(s−sqrt(q/p))². At this fixed point
```
g'(x_*) = λ / [(1−p+q)(1−q+p)]
         = λ/[1−(p−q)^2] = 1/2.
```
The fixed point has multiplicity exactly two (p≠q), so in the approaching direction, y_h=|X_h−x_*| obeys y_(h+1)=y_h−a y_h²+O(y_h³) with a>0. Taking reciprocals gives y_h=1/(ah)+O(log h/h²), and hence
```
f'(X_h) = 1 − 2/h + O(log h/h²).
```
In the symmetric case x_*=0 is a triple fixed point and f(x)=x−a x³+O(x⁵) at 0 with a>0. Squaring the variable or taking inverse squares gives X_h²=1/(2ah)+O(log h/h²), so f'(X_h)=1−3/(2h)+O(log h/h²). Multiplying the derivatives gives h^(−2) or h^(−3/2) respectively, up to positive channel-dependent constants. Indeed the logarithm of the derivative minus its leading harmonic term is summable.

## One missing leaf does not change the polynomial factor

Let Y_h be the downstream field at the target ancestor with h remaining edges, with that single target leaf omitted. For h≥1 the full and punctured fields differ by O_K(ρ^(h−1)), where ρ=c(K)<1. Removing one observation changes the first transported message by a bounded amount, and every further edge contracts that change by ρ while the sibling evidence is the same. This is the [single-read telescoping bound](https://github.com/eliottcassidy2000/math/blob/b534a493176555f96821461d432986a8709cddca/research/euler-asymmetric-tilt-has-logarithmic-depth-budget.md) applied to a specific deletion. The log of g' has bounded derivative (the difference of derivatives comes from two tilted probabilities). Hence the products of g'(Y_h) and g'(X_h) over h≥1 have a ratio bounded above and below by positive constants.

On the conditioned path to v, the tilted transition into the vertex with field Y_h has row difference coefficient exactly g'(Y_h). For binary row-stochastic matrices, signed row differences multiply under composition. The final edge is untilted and supplies λ. Thus the exact conditional TV is λ times ∏_{h=1}^{n−1} g'(Y_h). Substituting g'=f'/2 yields the asserted two asymptotics. This gives a simultaneously realized tilt profile, not independent choices of the extremum at each level.
