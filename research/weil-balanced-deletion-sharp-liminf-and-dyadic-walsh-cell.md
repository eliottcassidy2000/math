# Balanced deletions: a sharp liminf and the dyadic boundary of a Walsh obstruction

Let D_n be the largest number of **states** (not complementary pairs) such that every complement-closed deletion batch of at most D_n states can be omitted at optimal leakage 1/(n−1), with all survivors positive. Let M=binom(n,n/2). The [spectral repair](https://github.com/eliottcassidy2000/math/blob/3c0b2ec029d58063fad4f3aeee66a8fa60686cf3/research/weil-balanced-clock-slice-hypercontractive-deletion-guarantee.md) and the [Walsh-cell obstruction](https://github.com/eliottcassidy2000/math/blob/91a03b2db0a2779246630fecdcb4d1f52fc0f4de/research/riemann-artin-balanced-clock-deletion-obstruction-walsh-cosets.md) give
```
liminf_{n even→∞} n D_n/M = 1,       limsup_{n even→∞} n D_n/M ≤ 2.
```
For the equality in the liminf, take n=2^q+2 and s=q+1 named ports. The all-equal cell on those ports is forced positive since 2^(s−1)<n. Its uniform size fraction is 2^(1−s)(1+O(s²/n))=(1+o(1))/n. The lower side follows from spectral repair. The all-n upper bound uses s=ceil(log₂ n) in the same obstruction.

A sharp distinction at the dyadic boundary is not just a weakness of the Walsh lower bound: **for n=2^q sufficiently large, the all-equal cell on s=q+1 named ports can be omitted**, while leaving every other state positive and still attaining optimal leakage. This is a particular deletion, not a statement about arbitrary batches of its size.

## Uniform nonmonochromatic projection, then uniform balanced completion

First choose the marked signs uniformly from the 2^s−2 nonmonochromatic words, then complete uniformly to exact balance on the remaining m=n−s signs. All surviving states have strictly positive mass and the law is complement-symmetric. On the marked block, every nonempty even product has mean −1/(2^(s−1)−1)=−1/(n−1), by subtracting the two constant words from the full Boolean average. Set λ=1/(n−1), and let L be the marked sign sum. Given those signs, a remaining sign has mean −L/m. For a marked port i we have E(s_i L)=1−(s−1)λ=mλ, so cross pairs have mean −λ. The remaining pairs are all equivalent, and the pointwise total-balance relation Σ_{j≠i}s_i s_j=−1 forces their mean −λ too.

## Check higher cuts rather than assuming pair data suffice

Odd cuts vanish. By taking complements of cuts if necessary, reduce the number t of unmarked ports to t≤m/2. Write χ_A for the product of the marked part. Conditional on L, let f_j denote the product mean of j unmarked signs. Then f₀=1, f₁=−L/m and
```
(m−j) f_(j+1)=−L f_j−j f_(j−1).
```
This follows by multiplying the fixed unmarked total −L by any j-port product and summing over the inside and outside ports. In particular f₂=(L²−m)/(m(m−1)), and f₃,f₄=O(s³/m²) uniformly in |L|≤s, by the recurrence (a loose bound suffices). For j≤(m−s)/2 the sum of the absolute recurrence weights is at most one. The remaining O(s) steps to m/2 have weight sum at most 1+O(s/m), and so amplify by at most exp(O(s²/m)). Hence f_t=O(s³/m²)=o(1/n) for all 3≤t≤m/2.

For t=0 the claimed bound is exactly the marked even mean. For t=1 in a higher even cut |A| is odd and at least three; each term of E(χ_A L) is then a nonempty even marked mean −λ. Thus the absolute value is sλ/m=o(1/n). For t=2 in a higher even cut |A|≥2 is even. The constant −m term of f₂ contributes at most λ/(m−1) and the L² term at most s²/[m(m−1)], again o(1/n). Together with the exact singleton and pair cases, this proves feasibility.

## Archive transfers

- [Walsh cells](https://github.com/eliottcassidy2000/math/blob/91a03b2db0a2779246630fecdcb4d1f52fc0f4de/research/riemann-artin-balanced-clock-deletion-obstruction-walsh-cosets.md) impose positive mass below the dyadic threshold, but permit an extremal nonmonochromatic law precisely at equality.
- [Named cut residual](https://github.com/eliottcassidy2000/abstract-structures/blob/2191128cddc734e738f1fdd2a336378e60a81c8a/abstract-concepts/balanced-clock-named-cut-residual-projection.md) identifies the marked sum L as the coupling statistic. Its powers need control for higher cuts.
- [Spectral compression](https://github.com/eliottcassidy2000/abstract-structures/blob/38394c94f60a65f238e7ff04bd89855a31000143/abstract-concepts/balanced-clock-spectral-compression-deletion-guarantee.md) treats every batch, whereas the explicit completion treats one highly symmetric cell; neither theorem can replace the other.

This concerns the finite balanced-clock model only.
