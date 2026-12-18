# Every new Hasse lift digit moves in the same evaluation code

Use the [complete unramified packet with m=p^s<q=p^f](https://github.com/eliottcassidy2000/math/blob/adea935d62f2b46be6d2388af8121c7dac598b0e/research/witt-unramified-first-lift-bottlenecks-frobenius-rs-code.md), with odd p and monic normalized root polynomial Q≡X^q−X mod p. For the center with label a in the residue field, let L_a(Q) be p^(−s) times the coefficient of z^(m−1) of H_a(z)^(-m), where H_a(z)=Q(u_a+z)/(z Q'(u_a)). These L_a are integral.

For r≥1, fix all packet lifts through p^r and vary the next digit by replacing Q with Q+p^r B modulo p^(r+1), where deg B<q. Then
```
(L_a(Q+p^r B) − L_a(Q))/p^r ≡ B^[m](a) mod p
```
for all named labels at once. Thus the possible next-digit vectors form a translate of **the same Frobenius-permuted Reed–Solomon code at every level**, not merely the first. After rotating labels as before, its length is q, its dimension is q−q/p, and two distinct attainable next-digit vectors differ at no fewer than q/p+1 marked centers. Any ≤q−q/p named next digits can be set independently without disturbing the already fixed lower digits. Whether a whole coset includes zero can depend on those earlier digits; we do not assume it does.

## Proof
Normalize the representative u_a at each stage as the unique lift with that label. Its change lies in p^r O by simple-root Hensel lifting. In every positive order j<m,
```
[z^j]H_a = Q^[j+1](u_a)/Q'(u_a).
```
The numerator is zero modulo p because 2≤j+1≤m<q. The contribution of shifting u_a to the numerator's variation divided by p^r is also zero modulo p: it is a multiple of Q^[j+2], with j+2≤m+1<q. A change of denominator gives zero for the same reason. Hence the difference of H_a, at this order divided by p^r, is B^[j+1](a)/Q'(a) modulo p. Both H_a series are 1 modulo p through the indicated orders. Linearizing their negative m-th power is valid modulo p^(s+r+1): the term taking ℓ≥2 changes has valuation at least s−v_p(ℓ)+rℓ≥s+r+1 for odd p. The linear term is −m times the change of H_a, since the other factor is 1 modulo p. At top order divide by p^(s+r) and use m=p^s and Q'(a)=−1 modulo p. This proves the formula; the image code and its interpolation/distance follow from the exponent-digit rotation in the first-lift result.

This is an exact gluing law for a chosen **local coefficient**. It does not assert that this top coefficient is always the worst loss at every later level, nor that charts glue over Spec Z.
