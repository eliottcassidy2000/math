# The entire Pascal remainder has a sharp second coefficient scale

The [growing-order branch expansion](https://github.com/eliottcassidy2000/math/blob/06675a05150ecf6bfa4e6a7f3bd4d5b8bb3a249b/research/gilbreath-pascal-bank-growing-order-supergeometric-remainder.md) proved the leading logarithmic coefficient scale of its entire remainder H. For h_n=[z^n]H(z), with log 0=−∞, the next scale is also sharp:
```
limsup (log |h_n| + n log log n)/(n/log n) = 1.
```
This concerns the entire remainder after keeping the full branch, not the extra error after truncating the branch factor at n terms.

## Exact maximum-modulus scale

Use w=1−z, a=1/e and b=1−a. The pinned integral, with E(1−w)=exp(aJ(w)) and J(w)=Σ_(j≥1) w^j/(j j!), is
```
H(1−w)=−∫_0^1 t^(b−1) (e^(1−tw)+1) exp(a[J(w)−J(tw)]) dt .
```
For |z|≤R let r=R+1. The coefficients of J(w)−J(tw) are nonnegative for 0≤t≤1, so the integrand has absolute value bounded by t^(b−1)(e^(1+r)+1) exp(aJ(r)). On the negative real ray z=−R, restrict the positive integral to t≤1/r. On this interval J(tr)≤J(1), and e^(1−tr)+1≥1. Hence
```
aJ(R+1)−O(log R) ≤ log max_(|z|≤R)|H(z)| ≤ aJ(R+1)+O(R).
```
The identity J'(r)=(e^r−1)/r gives J(r)~e^r/r by l'Hôpital. Thus log max|H|~e^R/R, with leading constant 1 because a e=1. Cauchy's estimate at R=log n now yields the upper coefficient bound with constant 1.

## Why the coefficient constant cannot be reduced

Suppose all sufficiently large coefficients satisfy
```
log |h_n| ≤ −n log log n + C n/log n,   C<1.
```
In the absolute Taylor sum on radius R, set u=log n−R and divide the exponent of each term by e^R/R. For bounded u it is
```
e^u R[log R−log(R+u)+C/(R+u)] = e^u(C−u)+o(1)
```
uniformly. Its maximum over real u is e^(C−1). To justify maximizing and summing: choose a fixed D>|C|+3. When u≥D, the bracket before multiplication by R is ≤−1/R for large R and decreases with u, so that part of the absolute sum is bounded by a geometric tail. When −R/2≤u≤−K, the divided exponent is bounded above by 2e^u(|u|+|C|), tending uniformly to zero as K grows. When u<−R/2, boundedness of the coefficients gives the undivided exponent O(e^(R/2)log R). The middle range contains at most exp(R+D) terms, so summation raises the logarithm only by O(R). Letting K grow gives
```
limsup_R log(max |H|)/(e^R/R) ≤ exp(C−1)<1,
```
contradicting the integral lower bound. This proves the stated limsup rather than a pointwise lower bound on every coefficient.
