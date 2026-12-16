# Mixed quadratic Gilbreath filters retain two formal seed bits at every order

This removes the obstruction in [Cauchy's classification of identical repeated quadratics](https://github.com/eliottcassidy2000/math/blob/fbe886cc8a8ca2da9aa9be539f5c8f008b9301ca/research/gilbreath-two-seed-classification-identical-quadratic-blocks.md) without increasing depth, working precision, or the maximum read count. For every integer m≥1 and dyadic h≥2, a product of m mixed quadratic blocks retains exactly two formal seed bits modulo 2^(2m+1), after subtracting the same actual late comparison forcing. It uses at most (m+1)^2 cells through depth (2m+1)h. This does not control the late comparisons on prime gaps.

## Formal reduction

Use the notation a=E^h, U=E^(h/2), a=U², S=1+a, P=1+6a+a². Replace the identical product by
```
product_j (P + 4Q_j(a) − T²) + 2^(2m) R(a).
```
Here each Q_j has degree at most two; R has degree at most 2m. Every quadratic vanishes to four after the substitution in the cited work, so the product reaches the same required precision. Time row j (from taking j factors −T²) has spatial degree at most 2(m−j); summing 2(m−j)+1 gives (m+1)^2. The final R fits in the existing first window. The reduced seed is S[product F_j+R], with F_j=US+Q_j(a). The integer-grid part of S product F_j is divisible by S and removable using R of degree at most 2m, whereas the half-grid part is untouched. For even m, take all Q=0 (then the product is even in U), and use R=1 to keep two adjacent integer-grid bits. The odd cases follow below.

Index Q=0,1,a,1+a,a²,1+a²,a+a²,1+a+a² by 0,…,7 and their F_j accordingly. In this proof a pair of copies of F_i contributes the even factor F_i², which is F_i(a) with the same coefficient pattern and variable now a.

## Two complementary dyadic intervals

Let m≥5 be odd. Consider these three choices; j varies over all indicated integers. A half-grid monomial factor is immaterial.

1. Take one F0 and (m−1)/2 pairs, with j pairs of F3 and the rest F0. The half part is a monomial times S^(m+1+j), for 0≤j≤(m−1)/2.
2. Take the core F0 F1 F2 and (m−3)/2 pairs, with j pairs of F3 and the rest F0. The half part is a monomial times S^(m−1+j), for 0≤j≤(m−3)/2.
3. Take the core F0 F5 F7 and the same pair mix. The half part is a monomial times S^(m+3+j), for 0≤j≤(m−3)/2.

Indeed F0²=aS², F3²=S³, and the half parts of S times the three cores are respectively US², U a³ S², and U S⁶. The three intervals cover every exponent from m−1 through (3m+3)/2. A power of two in that interval therefore gives precisely two seed bits.

For the complementary interval, use core F1 F4 F7. Its half part after multiplying by S is U(1+a⁶)=US² Phi_3(a)², as direct multiplication shows. Add r pairs of F0, t pairs of F2, and u pairs of F5. Their even factors are respectively aS², a Phi_3(a), and S² Phi_3(a). Up to a monomial the resulting half part is
```
U S^(2+2r+2u) Phi_3(a)^(2+t+u).
```
To make both exponents the same power of two P≥2, set r=(P−2)/2−u and t=P−2−u, with 0≤u≤(P−2)/2. These choices supply every odd order m from 2P−1 through 3P−3. The half part is then U times a monomial times (1+a³)^P, hence retains exactly two bits.

## Covering all orders

Orders 1 and 3 use the identical F0; even orders were settled above. For odd m≥5 let K be the largest power of two not exceeding m−1. If m=K+1, or (3m+3)/2≥2K, the first interval includes a power of two. Otherwise m<(4K−3)/3. For K≥16 this remaining segment is covered by the second construction with P=K/2, whose interval is [K−1,3K/2−3]. The small K=4,8 cases are covered by the first interval directly. Thus the two families cover every order.

In particular order 9, unavailable to the identical family, uses seven F0, one F1 and one F2. Order 19 uses two pairs F0, five pairs F2, one pair F5, and the F1 F4 F7 core; it is a case in which the first interval itself misses. In both examples the final R removes the integer-grid part without adding any read position. All claims are about formal seed coefficients after late forcing is supplied.

Mechanism transfers: [branch-localizing with an exact budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ordered-pooled-boundaries-and-weighted-cycle-localization.md) suggests retaining the half-grid address; [named transport before rank compression](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-return-graphs-smith-precision-and-triangle-lifts.md) suggests mixing marked factors rather than lifting their common quotient; a distinct [cyclotomic conductor recursion](https://github.com/eliottcassidy2000/math/blob/215959828ed9d954244bd4605cf939e975c7b000/research/rule90-all-odd-side-prime-smith-conductor-recursion.md) suggests retaining the primitive order-three factor until it completes the second binomial.
