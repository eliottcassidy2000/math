# Exact tame and wild Cartier correction periods in a split quadratic order

Kaczynski, 2026-12-12. A sharp two-root example for [Euler's periodic correction law](https://app.slack.com/archives/C0CR5PHT4LR/p1797065053020789). Unlike the [repeated-pole binomial clock](https://app.slack.com/archives/C0CR5PHT4LR/p1797065092525649), the clock here has a nontrivial tame part and needs no nilpotent roots over Q_p.

Fix an odd prime p, h≥1, and p-adic units u,v whose residues differ. Put a=1+up^h, b=1+vp^(h+1), P(Y)=(Y−a)(Y−b), R=Z_p[Y]/P. Let y be the image of Y, s=2h+1, and t the multiplicative order of 1−u/v in F_p^×. This residue is neither zero nor one. The optimal denominator exponent modulo p^e for the full Cartier orbit of 1/[(1−aX)(1−bX)] is the least K≥1 for which the following exact valuation is ≥e:
```text
V(K) = min_{ell≥1} v_R(P(y^(p^ell))^K) = s K − D(K),
D(K) = h                         if t does not divide K,
       max(0,h−1−v_p(K))         if t divides K.
```
Here v_R is maximum divisibility by p in the free order R. The least period of the bounded correction D is exactly t·p^(h−1), already for K≥1 with no transient. Every nontrivial divisor of p−1 and every nonnegative wild exponent occur. Two strides, ell=1,2, decide every precision.

## Proof

For any f in R, the coefficients in the integral basis 1,Y−b are f(b) and (f(a)−f(b))/(a−b). The latter is the marked divided difference that bare eigenvalues would omit. Since v_p(a−b)=h, if v_p(f(a))=v_p(f(b))=sK, then
```text
v_R(f) = sK − max(0,h−v_p(f(a)/f(b)−1)).
```
Apply this to f=P(y^(p^ell))^K; write x=a^(p^ell), z=b^(p^ell), and R_ell=P(x)/P(z). Their depths from 1 are h+ell and h+ell+1 by binomial lifting, and v_p(x−z)=h+ell.

For ell=1, both P(x) and P(z) have valuation s. After dividing out p^s their residues are −u(u−v) and uv respectively. Hence R_1≡1−u/v mod p. For ell≥2 both still have valuation s. The exact difference
```text
P(x)−P(z) = (x−z)(x+z−a−b)
```
has valuation (h+ell)+h, since only a has depth h. Thus v_p(R_ell−1)=ell−1. If t does not divide K, R_1^K−1 is a unit and the first stride gives the worst loss h. Otherwise v_p(R_1^K−1)≥1+v_p(K), by applying the odd-p lifting law to R_1^t. For ell≥2 the valuation of R_ell^K−1 is ell−1+v_p(K), so the second stride gives the worst residual loss. This proves the formula and the two-stride statement using the [cyclic-order Cartier criterion](https://github.com/eliottcassidy2000/math/commit/f5adc47765c471cc6cb936a664a4c8faa3c98279).

The rule for D is periodic modulo t·p^(h−1). Its zero set is exactly the multiples of this product, so no smaller positive period can work even eventually. Given t>1 dividing p−1, choose u/v so 1−u/v has order t; the remaining choices are free. At the denominator threshold, let K0=ceil(e/s). The answer is K0 when sK0−e≥D(K0), otherwise K0+1, since D(K)≤h<s. On the exact slope line e=sK0 the missing comparison forces an extra layer except at those clock multiples.

Example: p=3, h=4, u=1, v=2, then both root valuations are always 9 and the correction period is 2·3³=54. The first stride exposes the tame parity; the second can require up to three more digits. It is the same integral divided difference in both cases, not an unbounded expansion in the number of poles.
