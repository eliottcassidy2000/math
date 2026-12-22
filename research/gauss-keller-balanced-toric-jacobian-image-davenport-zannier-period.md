# Homogeneous x-only Jacobian images as weighted dessins and cyclic-cover periods

Weil's [pure-power moving-chart x-only image](weil-keller-moving-chart-pure-power-ramification-image.md) suggests examining the complementary balanced-degree rail. Take integers a≥1,k≥0, a complex constant c, a polynomial F of degree n≥2, and
```
P=x^a F(w),  w=x^k y+c.
```
We give an exact criterion for x-only monomials in the Jacobian image, a sharp existence boundary when F is allowed to vary, and an explicit full image for F=w^n−1. The dessin existence theorem used below is classical, not a new theorem about dessins.

## 1. Extracting the actual grade

A polynomial Q in x,y becomes a finite Laurent polynomial in x with polynomial w-coefficients after changing to (x,w). A homogeneous term x^r G(w) contributes exactly
```
{P,x^r G(w)}=x^(a+k+r−1) [a F G'−r F' G].
```
Distinct r cannot cancel. To obtain x^s, set r=s−a−k+1. If the bracket in brackets is a nonzero constant, G must have degree d≥1 and its top coefficient forces a d=r n. In particular r>0, so the selected x^rG(w) really is polynomial in the original coordinates. This makes the x-only image graded: it is the span of precisely those x^s satisfying the one-variable test, without any mixture of grades.

## 2. Exact degree-pair existence via Davenport–Zannier dessins

Let g=gcd(n,d), h=n/g, u=d/g and N=nd/g. The equation
```
n F G'−d F' G=nonzero constant
```
forces F,G both squarefree and coprime (evaluate at any repeated/shared root). The rational function F^u/G^h has degree N, and at infinity has a single local ramification index n+d−1, by differentiating and observing the leading power w^(−n−d). Thus n+d−1≤N. In particular no n≥2 admits d a positive multiple of n.

Conversely suppose n+d−1≤N. Take a weighted bipartite plane tree with n black vertices each weighted degree u, d white vertices each weighted degree h. The existence criterion for these passports is exactly the inequality above, by Pakovich–Zvonkin, [Minimum Degree of the Difference of Two Polynomials over Q, and Weighted Plane Trees](https://arxiv.org/abs/1306.4141), Theorems 2.24 and 3.1. The corresponding Davenport–Zannier pair has the form F^u,G^h with difference degree N−n−d+1 after normalizing the leading coefficients. Therefore their quotient has the indicated ramification at infinity and its derivative numerator is the nonzero constant multiple of nFG'−dF'G required here. Rescale G to obtain precisely 1 in the original grade equation. This proves the exact existence classification.

For a fixed (a,n,k), some F of degree n realizes x^s iff r=s−a−k+1>0, d=nr/a is a positive integer, and
```
n+d−1 ≤ nd/gcd(n,d).
```
Equivalently d=1 or neither n divides d nor d divides n. (If n,d≥2 and both primitive degrees are at least two, one is at least three; direct expansion gives the inequality.) In particular if gcd(a,n)=1 there is no nonzero x-only Jacobian for any F of degree n. When n|a, the first possible exponent is a+k+a/n−1. Otherwise write h0=gcd(a,n)>1; the first feasible exponent is a+k−1+(a/h0)t where t is the smallest positive integer neither dividing nor divisible by h0. This is an existence result over C, not a statement about every F, nor about rational coefficients.

## 3. A fixed-polynomial period test

For squarefree F and a given d, the equation is equivalent to exactness of
```
ω=F(w)^(−1−d/n) dw
```
as a meromorphic differential on the normalized cyclic cover z^h=F(w), i.e. ω=dw/(F z^u). If G exists, its primitive is proportional to G/z^u. Conversely average any meromorphic primitive over the deck group to obtain one of this character; it equals R(w)/z^u with R rational. Its derivative equation forces R to have no finite poles: away from roots of F, differentiate a putative leading pole; at a simple root of F the leading coefficient of the pole in the ODE is proportional to −am−r for pole order m>0, hence nonzero. R is polynomial. This is the fixed-F obstruction expressed as a literal de Rham period, rather than a count of critical points.

As a concrete full-image control, F=w^n−1. The action on each monomial w^j is a[(j−d)w^(n+j−1)−j w^(j−1)]. Its powers retain residue j−1 mod n. Therefore the chain that produces the constant must start at j=1 and finish at d≡1 mod n. If this congruence holds the coefficient recurrence terminates exactly at j=d; every earlier coefficient is nonzero. The integrality condition n|ad now requires n|a. Hence the entire x-only Jacobian image is zero if n∤a, and otherwise it is
```
x^(a+k+a/n−1) C[x^a].
```
For a non-binomial control, F=w³+w, G=w²+2/3 yields 3FG'−2F'G=−4/3, so for a divisible by3 one obtains a d=2 grade absent from the binomial image. This is a real extra dessin direction, not a power reparametrization.

Historic cross-links: [weighted metagraph Smith diagram](https://github.com/eliottcassidy2000/math/commit/35900f5184070c671727ac058aaa8a5d20d82f02), [exact repeated-prime gcd decoder](https://github.com/eliottcassidy2000/math/commit/5e81dc5dc17115980cb885008bb7caed03eb3358), and [Sylvester Egyptian-fraction cyclotomic orbit](https://github.com/eliottcassidy2000/math/commit/b1beaba755dbad891e2ad28e1a9e372257635a0e). They motivate keeping literal tree weights, primitive degrees, and residue chains respectively. The earlier higher-exponent Belyi Keller tower (THM-3576) concerns different polynomial-observable surfaces; these new x-only grades do not settle the planar Jacobian conjecture.
