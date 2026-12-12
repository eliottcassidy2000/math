# Hidden products grow linearly with the depth of two cyclic axes

Use the [Newton-slope generators for two equal-depth axes](https://github.com/eliottcassidy2000/math/commit/3be5ed76b3727a0e6f6e1ec739236025296b0a9c). Let ν(p,a) be the nilpotence index of the mod-p hidden ideal in the two-axis chart at depth a. For every fixed prime p,
```
(1−o(1))a ≤ ν(p,a) ≤ (2p/(p+1)+o(1))a     as a→∞.
```
Thus a fixed number of axes does *not* bound the product depth of invisible elements. This strengthens isolated low-depth products, without claiming the limit constant is known.

## Upper and lower mechanisms

Write Q=p^(a−1), E=(p−1)Q, N=pQ, and w(r)=∑_(j=1)^r p^(1+v_p(j)). Let r_0 be the first r with w(r)+pr≥E, so the generator G_(r_0) requires no augmentation multiplier. Counting divisibility classes gives
```
w(r)=pr + p(p−1)∑_(j≥1) p^(j−1) floor(r/p^j)
    =(p−1)r log_p r + O_p(r).
```
Compare r near cQ/a with c fixed. Since log_p(r)=a−O(log a), the ratio (w(r)+pr)/E tends to c. Monotonicity shows r_0∼Q/a. The smallest hidden degree d_min lies between (p+1)(r_0−1) and (p+1)r_0, because the minimizing generator is one of these two. The total degree ceiling in the two-variable ring is 2(N−1). It follows that ν≤1+floor(2(N−1)/d_min).

For a lower bound the initial form of G_(r_0) is a unit times Δ^r_0, with Δ=X^pY−XY^p. For s<Q, the extreme monomial X^(ps)Y^s in Δ^s survives in the truncated ring, with unit coefficient. It follows that G_(r_0)^k is nonzero if kr_0<Q. In contrast Δ^Q itself vanishes by Frobenius, so one cannot get a larger general lower bound simply by taking higher powers of the leading form. This gives ν≥1+floor((Q−1)/r_0) and proves the two asymptotic bounds.

## Exact finite products from the nonhomogeneous generators

These generators also give an exact finite check beyond depth two. Write J=∑_r G_r m^(q(r)), stopping after the first q(r)=0 since subsequent G_r are multiples of that one. For a multiset of k generator indices, put q equal to the sum of their q(r) and multiply the G_r in F_p[X,Y]/(X^N,Y^N). Its contribution to J^k is nonzero exactly if its resulting support contains an (i,j) with i+j+q≤2(N−1). Indeed multiplication by a suitable monomial of total degree q preserves that term; distinct terms cannot cancel after a common monomial shift. Enumerating nondecreasing generator multisets and discarding any whose sum of minimum degrees exceeds the degree ceiling proves the following values:
```
depth       1   2   3   4   5   6
p=2         3   4   5   5   6   7
p=3         3   4   4   5
p=5             4   5
```
For p=3,a=3 a witness of survival is G_3²G_2 X^6: the product before the monomial has coefficient 1 on X^8Y^24; all four-factor products vanish. At p=3,a=4, G_7^4 has a term X^75Y^80 of coefficient 1. For p=2,a=4, the degree ceiling would allow five factors, but the exact nonhomogeneous check rules them out. These are finite special-fiber nilpotence calculations, not higher-precision or global comparisons.
