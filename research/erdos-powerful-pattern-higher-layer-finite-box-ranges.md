# Higher powerful layers improve the finite-box transfer exponent

The [square-layer finite-box law](https://github.com/eliottcassidy2000/math/blob/a28d1d7973e32c73f7ce45507db6585f068917c5/research/gauss-erdos367-935-powerful-window-finite-box-two-thirds.md) extends to any fixed least valuation r≥2. Let B_r(m)=∏_{v_p(m)≥r}p^{v_p(m)}. For fixed distinct offsets, the exact marked B_r vector over n∈[X,2X] differs from its Haar CRT law by
```
O_(r,offsets,ε)(X^(−(r−1)/(r+1)+ε))
```
in total variation, also jointly with any fixed residue. For example, cube-only tests have error **X^(−1/2+ε)**. The single-window cubic tail therefore transfers relatively up to T≤X^(3/4−δ), provided T→∞. Mixed square/cube tests still use the square layer's X^(−1/3+ε) error since the square information is not determined by cubes.

## Prime-by-prime transfer

Put Q_r(m)=∏p^floor(v_p(m)/r) and Z=X^(1/(r+1)). A discarded prime p>Z with p^r dividing one of the offsets costs O(X Z^(1−r)+X^(1/r)) starting integers. Here X^(1/r)≤X^(2/(r+1)). If all prime factors are at most Z but the product of the marked roots passes Z, stop at the first crossing. It gives root-product b∈(Z,Z²] and a compatible family d_i^r | n+a_i with product b. Its congruence modulus is at least b^r/C, since pairwise gcds divide fixed offset differences. Summing the bound O(X/b^r+1) with the divisor multiplicity b^ε costs O(X Z^(1−r+ε)+Z^(2+ε)). These terms balance at X^(2/(r+1)+ε).

The retained valuation chain is 0,r,r+1,…, so its finite-difference inversion uses at most two predecessor levels in each prime coordinate. Accordingly a bounded test of the exact vector has marked divisor coefficients bounded by ∏_i 2^ω(e_i), exactly as in the square proof. A root of size q has at most r^ω(q) higher-layer lifts. Truncating the inversion at total root product Z costs O(Z^(1−r+ε)) in Haar expectation and the first-crossing probability times X^ε in the empirical sample. Each retained marked tuple contributes O(1/X) error, totaling O(Z^(1+ε)/X), which is smaller than the claimed error.

More generally, in the [two-layer cover formula](https://github.com/eliottcassidy2000/math/blob/04e91de7ba9ffcad5d9129945316bf0a3c011220/research/erdos-powerful-pattern-mixed-square-cube-cover.md), the entire power exponent transfers to actual windows at T=X^t whenever tη<1/3. For cube-only tests replace 1/3 by 1/2. The strict inequality allows the fixed log losses in the lower bound and does not give pointwise maximal estimates.