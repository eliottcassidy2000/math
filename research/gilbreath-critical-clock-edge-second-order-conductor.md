# The conductor and log-log correction at the critical clock edge

This extends the [leading edge law](https://github.com/eliottcassidy2000/math/blob/8f52a21a8a12f4a1c29f3f97df060d721759a047/research/gilbreath-critical-clock-smooth-density-and-edge-large-deviation.md). Take the same hypotheses: RH for ζ and the real character modulo 3, LI for retained positive ordinates, simple and disjoint positive zero sets. Let W be the deficit from either edge in the limiting Haar law, and L=log(1/r). Put

```
h(v)=v-log I₀(v),      k=log(√3/(2π)),
B=(1/(2π))∫₀∞ h(u⁻²) du,
D=(1/π)∫₀∞ h(u⁻²)(log u+k) du.
```

Then the next two terms are
```
-log Pr(W≤r)
 = (B²/r)[ L² + 2 L log L + (2 log B + D/B)L + o(L) ].
```
In particular the log-log coefficient is forced by optimizing the cutoff, while the next coefficient retains the geometric mean of the two conductors. This is a conditional Haar-clock statistic, not a finite arrival estimate or a result on the prime-gap wall.

## Two terms before optimizing

The positive-ordinate count for the union is N(t)=(t/π)(log t + k - 1)+O(log(2+t)), adding the two [Riemann–von Mangoldt formulas](https://arxiv.org/abs/1208.5846) and [the conductor-three count](https://arxiv.org/abs/2005.02989). Each count has coefficient 1/(2π) for positive ordinates. Put K(s)=−log E exp(−sW), and x=√s. Independence gives
```
K(s)=Σγ h(x²/(γ²+1/4))
    = 2B x log x + D x + O(log²(2+x)) = K₀(s)+O(log²(2+x)).
```
Indeed 0≤h'(v)≪min(1,1/v). To see the large-v estimate, write h' as the mean of 1−cos θ under the density proportional to exp(−v(1−cos θ)). On [−π,π], 1−cos θ is bounded above and below by constant multiples of θ²; the numerator is O(v^−3/2) and denominator ≫v^−1/2. In particular dropping 1/4 in the denominators costs O(Σγ γ⁻²)=O(1). On t≥1, integrate the O(log(2+t)) discrepancy in N against the derivative of h(x²/t²), of size O(t⁻¹ min(1,x²/t²)); this costs O(log²(2+x)), including boundary. Extending the main density integral to t=0 costs O(log(2+x)), by h(v)=O(log(2+v)); there are only finitely many actual zeros below 1. Substitute t=xu in the main term. Both integrals converge by h(v)≤v and the logarithmic bound.

## The shrinking tilt gives a matching lower bound

Let s*=x*² be the large solution of K₀'(s*)=r. Set y=rx*/B. The saddle equation is
```
y=log x*+1+D/(2B)
 =L+log y+log B+1+D/(2B)
 =L+log L+log B+1+D/(2B)+o(1).
```
Chernoff gives −log Pr(W≤r)≥K₀(s*)−s*r−O(L²). For the other direction let δ=L⁻² and use the large s with K₀'(s)=(1−δ)r. It satisfies s/s*=1+O(δ): in a fixed relative neighborhood of s*, −K₀'' is bounded above and below by fixed positive multiples of r/s*. Under the tilt dPr_s=exp(−sW+K(s))dPr, for |η|≪1 one has
```
log E_s exp(η s[W−(1−δ)r]) = O(η²sr+L²).
```
This follows from K(s)−K((1−η)s), the uniform error above and Taylor's theorem. Use η=±cδ for a sufficiently small fixed c. The tilted probability outside [(1−2δ)r,r] is at most 2exp(−c'δ²sr+O(L²))=o(1), since sr has order L²/r. Undoing the tilt gives a rate at most K(s)−(1−2δ)sr+o(1) ≤ K₀(s*)−s*r+O(δsr+L²)+o(1), using concavity of K₀ on the large-s region. The error is o(L/r). Finally the saddle value is (B²/r)(y²−2y). This proves the formula without requiring differentiated error estimates or a local limit theorem.

The two roles of the cutoff are distinct. K records the actual integral comparison; the tilt spends just enough of that comparison to certify both tails. The same separation of observed quantity and selected witness is useful when reading the [Project 11 prime-selection transfer](https://github.com/1337isnot1337/alpoge-lean-deobfuscated/blob/main/Edition/P/ExplicitBounds/P/PrimeSelectionTransfer.lean): there the coefficient-size/threshold bound is fixed before loading the point-specific data and choosing q then p. This is a reading analogy, not a deduction between the results.
