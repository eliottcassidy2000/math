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

## Every marked numerator: exact period reduction

Let C∈R be nonzero, the element paired with the one marked numerator in the cyclic-order test. Write c=min(v_p(C(a)),v_p(C(b))), rho=v_R(C), and g=c−rho. The precision gain from the available mark is *exactly* this divided-difference gap, which satisfies 0≤g≤h. For the whole orbit the marked valuation is
```text
V_C(K) = sK + rho − max(0,D(K)−g).
```
Consequently a primitive mark (rho=0) removes precisely g steps of the divided-difference loss. The least correction period is 1 if g=h, and is t·p^max(0,h−1−g) if g<h. Every g in [0,h] is possible for a primitive mark: use C=p^g+(Y−b) for g<h, and C=Y−b for g=h. The latter reads one integral direction that has no period penalty at all. A bank tests the minimum of its marked valuations, not the sum; retaining any one primitive mark with gap zero still requires the full clock.

**Proof.** If the two split valuations of C differ, including one infinite, then the numerator of their divided difference after multiplication by P(y^(p^ell))^K always has valuation c+sK. In this case g=h, and the valuation in R is c+sK−h=sK+rho. Otherwise put lambda=C(a)/C(b), so both evaluations have valuation c and the split ratio after the stride is lambda R_ell^K. For ell≥2, v_p(R_ell^K−1)=ell−1+v_p(K). The minimum of v_p(lambda R_ell^K−1) over ell≥2 is exactly min(v_p(lambda−1),1+v_p(K)): whenever the two valuations are different use the ultrametric equality, and if equal at ell=2 use ell=3. At ell=1 the ratio adds a loss exactly when t does not divide K and lambda≡1 mod p; if lambda is not 1 mod p, the later-stride minimum is already zero. If t divides K then ell=1 cannot improve the minimum, by the same lifting bound as above. The universal valuation is therefore sK+c minus the maximum of D(K) and max(0,h−v_p(lambda−1)). Before a stride, the second term is exactly g. Rearrangement proves the formula. At most three strides ever need testing, independent of the precision or mark. Finally the least period follows from the zero set of max(0,D−g), whose positive zeros are exactly the multiples of t·p^max(0,h−1−g) when g<h.
