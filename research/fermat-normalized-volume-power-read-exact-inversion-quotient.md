# A symmetric power read loses exactly inversion under a sharp slope test

[Hadamard's invariant normalization](https://github.com/eliottcassidy2000/math/blob/13c0a810fc470787db7a1ed27445fbe78da095bd/research/fermat-volume-inversion-weight-and-permanently-blind-normalization.md) erases the named inversion bit at all delays. If there are more than two local branches, it is natural to ask whether it loses anything *besides inversion*. At odd p≥5 the answer is no under an explicit unit-slope test.

Use the earlier U(m) and its normalization (widetilde U(m)=m^{-\nu/2}U(m)), on m∈1+p Z_p and m≠1. Assume p∤d and (b_1=(2d+3B)/24) is a p-adic unit. Put e=v_p(m−1) and use the normalized delayed ratio
```
R_r(m) = U_tilde(m^r) / [r^(2d) U_tilde(m)],     r>1.
```
For two parents with the same exact present normalized read, (R_r) is identical when the parents are inverses. Otherwise its first difference occurs at valuation
```
2e + v_p(r²−1).
```
The integer r is allowed to be divisible by p; the stated delayed ratio divides out its known power factor before comparing. Thus one delayed read distinguishes all quotient branches, not the original invisible inversion bit. For example p=7,d=3,B=0 gives three quotient branches (six marked branches), and r=2 separates the quotient at digit 2e+1.

## Logarithmic quotient and the unit slope

Put x=log m and y=x². In characteristic zero, with the near-one square root, the even normalized expression is
```
U_tilde(m) = x^(2d) · A(y),
A(x²)=2^B · cosh(x/2)^B · (sinh(x/2)/(x/2))^(2d).
```
Write A/2^B=1+b₁ y+b₂ y²+…. The coefficient of y is exactly b₁ as stated. At level i the valuation of b_i is at least (-\lfloor 2i/(p−1)\rfloor): this holds for each divided factorial in the two power series by the elementary factorial valuation, and products preserve the bound. This also proves convergence on (y∈p^{2e}Z_p).

Now (R_r=A(r²y)/A(y)). Divide (A(r²y)-A(y)) by (r²−1); term i is multiplied by the integral sum (1+r²+\cdots+r^{2(i−1)}). Its linear term after normalizing by 2^B is (b₁ y). For i≥2 the difference quotient of its y^i term, evaluated at two points of p^(2e)Z_p, is divisible by p because (2e(i−1)−\lfloor 2i/(p−1)\rfloor≥1). Division by the unit A(y)/2^B does not change the linear isometry: its own varying factor contributes a further y and hence at least one extra digit. In detail, with B_r(y) the divided numerator normalized by 2^B and a(y)=A(y)/2^B, the difference of B_r/a at two points is a unit times (B_r(y_1)-B_r(y_2)), up to a correction containing (B_r(y_2)[a(y_2)-a(y_1)]). The correction has higher valuation since (B_r(y_2)∈p^{2e}Z_p) and a is integral Lipschitz on the ball. Therefore
```
v_p(R_r(y₁)−R_r(y₂)) = v_p(r²−1)+v_p(y₁−y₂).
```

The present read is (y^d A(y)). For a given nonzero read its valuation fixes e, and on the rescaled unit (y/p^{2e}) there is one lift per residue root by Hensel, since d is a unit. Genuine y-values in this description have square normalized residue, because y is the square of x. Hence any distinct genuine quotient branches differ already mod p on that rescaled circle and (v_p(y_1-y_2)=2e). Equal y means x'=±x and therefore m'=m or m^(-1). In the example d=3,p=7 the normalized squares form a group of order three, and all three Hensel branches have square normalized residue.

The slope may fail to be a unit; then this exact one-read bound is not asserted. This is a local theorem about which orientation mark survives normalization, not a Fermat-prime or global rational-height conclusion. It uses [the named all-lag inversion calculation](https://github.com/eliottcassidy2000/math/blob/bd42650dbc1dcdd8b7dea0ab370e53b49a5eeb0c/research/berggren-all-fermat-factors-volume-lag-inversion-exact-depth.md), [the marked local scalar precision ledger](https://github.com/eliottcassidy2000/math/blob/ad4b13e4d8ba923c86895203cf8a43a0fe467cce/research/witt-scalar-multiple-subfield-norms-divisor-profile.md), and [the exact hidden-mode repair for the overlapping Rule 90 lattice](https://github.com/eliottcassidy2000/math/blob/331c8c5d66ab292730e7bff2502496bb90bceda6/research/rule90-triple-overlap-triangular-resonance.md) as different examples of retaining a quotient and identifying the specific lost information.
