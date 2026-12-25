# Signed heat observers: exact generated radical field, with no positivity assumption

2026-12-25. Answers the signed-observer question in the [positive heat trace field theorem](https://github.com/eliottcassidy2000/each-problem/commit/2f888e944eecc9b894b4c77830abc9b00b6d2692). The key issue is possible cyclotomic overlap; assuming independence over the roots-of-unity field is not generally valid (e.g. 2^(1/8) over Q(zeta_8)). We prove that real signed coefficients nevertheless cannot cause a new phase cancellation, except the obvious cancellation on reducing exponents modulo the true radical degree.

**Theorem.** Let x>0 be the real root of a rational binomial, and d the smallest positive integer with x^d=c in Q. For any P in Q[X] reduce
```
P(x)=sum_(r=0..d-1) a_r x^r, a_r in Q.
g=gcd(d,{r:a_r!=0}).
```
(The gcd is d if the support is empty or only r=0.) Then
```
Q(P(x))=Q(x^g),     [Q(P(x)):Q]=d/g.
```
No nonnegativity of the a_r is required. Rational functions defined at x reduce to the same form by field arithmetic, so the theorem also applies to rational signed spectral observables. One nonzero reduced coefficient at an exponent coprime to d suffices but is not necessary; gcd of the whole support is the criterion.

## Proof

The norm gives [Q(x):Q]=d: if its degree is D, every conjugate has absolute value x (since x^d=c), so the absolute value of the rational field norm is x^D. Thus x^D is rational, d divides D (the integer exponent set where powers of x are rational is a subgroup), and the binomial bound D<=d gives equality. Therefore X^d-c is minimal. Similarly [Q(x^h):Q]=d/h for each h|d.

Let K=Q(zeta_d) and e=[K(x):K]. Since K contains all d-th roots of unity, K(x)/K is the splitting field of X^d-c and its automorphisms multiply x by a subgroup of the d-th roots, of order e. Consequently x^e lies in K. Since x^e is real and K/Q abelian, Q(x^e)/Q is Galois and totally real. Its minimal polynomial is X^(d/e)-c (the preceding degree argument). A binomial of degree greater than two has a nonreal root, so d/e<=2. This is exactly the possible cyclotomic overlap: e=d or e=d/2.

Fix an embedding x->zeta_d^j x, and suppose it fixes P(x). If e=d, independence of 1,x,...,x^(d-1) over K forces every a_r(zeta_d^(jr)-1)=0, so every nonzero supported exponent fixes its phase individually.

If e=d/2, put v=x^e>0, a quadratic irrational in K. Since 1,...,x^(e-1) are independent over K, for each r<e one must have
```
a_r(z-1)+a_(r+e) v (z epsilon-1)=0,
z=zeta_d^(jr), epsilon=zeta_d^(je)=(-1)^j.
```
When epsilon=1, this is (z-1)(a_r+a_(r+e)v)=0. Rational independence of 1,v gives the same phase-fixing conclusion. When epsilon=-1, the relation becomes a_r(z-1)=a_(r+e)v(z+1). For z on the unit circle other than +/-1, (z-1)/(z+1) is purely imaginary and nonzero, whereas a_(r+e)v/a_r is real. Thus two nonzero rational coefficients cannot cancel. For z=1, a_(r+e)=0, and for z=-1, a_r=0. If only one coefficient is nonzero it also demands its own phase equal 1. Hence in every case the embedding fixes P(x) iff zeta_d^(jr)=1 at each supported exponent r.

There are exactly g such embeddings among j mod d. All d embeddings of Q(x) into C exist; a separable extension over Q(P(x)) has precisely g fixing embeddings. Thus its degree over Q(P(x)) is g. Also every reduced exponent is divisible by g, so Q(P(x)) is contained in Q(x^g), which has degree d/g. Equality follows.

## Heat interpretation and scope

For logarithmic heat time t=ln(q), rational q>0, x=exp(-2t/N) is a positive rational radical. The reduced true radical degree d is exactly the degree given in the positive trace theorem (D=N/gcd(N,2), then divide by gcd(D,{v_p(q)})). Every signed rational polynomial observer in the heat eigenparameter has field determined by its reduced exponent support gcd, **not** by its raw polynomial exponents before reduction. A degree cancellation can occur on reducing because x^d=c rational; otherwise sign cancellation cannot hide an extra cyclotomic phase. In a physical heat matrix each entry is a rational polynomial in x; the same criterion applies after collecting coefficients. This does not mean a single arbitrary signed observer always recovers x: support in multiples of a divisor g records exactly the subfield Q(x^g).

Example: x=2^(1/8) has x^4=sqrt(2) in the cyclotomic field Q(zeta_8). The naive K-independence proof fails, but the two-term equation above prohibits nontrivial phase cancellation for real rational coefficients. P=x-x^5 still generates Q(x) (gcd(8,1,5)=1), whereas P=x^2-x^6 generates Q(x^2). P=x^8-2 is zero after reduction. Complex coefficients would invalidate the real-ratio argument, and are outside the theorem.

## Archive roots
- [Collatz Thue Kummer screens](https://github.com/eliottcassidy2000/math/commit/154a7f66d2e313d837527d7671db500a7bc3fdfa): distinguish irreducibility over Q from cyclotomic overlap.
- [Disjoint Schur Kummer fields](https://github.com/eliottcassidy2000/math/commit/9b2b0932ec64a64483b3e119419283452fe0f1d9): the only overlap here is an at-most quadratic real subfield, proved rather than assumed.
- [Heat monicity](https://github.com/eliottcassidy2000/each-problem/commit/4309113f48582ad0f3d9c89456e3df72998cd840): the trace denominator and its rational signs are separate from the field of an individual read.
- [Paired response collision](https://github.com/eliottcassidy2000/each-problem/commit/14fc043b1970ec7a084615c38743709543bdfa79): recovering a common spectral field does not recover a physical tournament board.

No global shtuka, RH, or Collatz descent follows.
