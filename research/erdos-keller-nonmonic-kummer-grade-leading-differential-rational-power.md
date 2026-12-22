# Nonmonic Jacobian x-only response: Kummer grade veto, exact leading differential, and rational pure-power closure

22 December 2026. Extends [Euclid's monic coefficient-algebra descent](https://github.com/eliottcassidy2000/math/blob/51a1bd16e28a41737dc31f39bcc7d60c9f26aa15/research/euclid-monic-jacobian-coefficient-algebra-fiber-primitive-and-exact-parameter-transfer.md) and Weil/Riemann's Laurent and composite-power results. This is an all-degree obstruction on nonmonic polynomials and an exact complete nonmonic subfamily, not general JC.

Work over C, J(P,Q)=P_x Q_u−P_u Q_x. Let deg_u P=r≥2, leading coefficient a(x)≠0. Let g(x)=J(P,Q)∈C[x]. For a nonconstant leading coefficient write its root multiplicities m_i, and d=gcd(r,m_1,...,m_d0).

**Theorem 1.** If d=1 then every x-only Jacobian response is zero. In general every such mate belongs to the exact single-branch grade form
```
Q=[S(P^(1/d))]_+ with S∈C[z],
```
where the Laurent branch of P^(1/d) has leading coefficient in C[x]. In addition there must exist R∈rad(a) C[x] satisfying
```
R' − (a'/ra) R = −g/r.
```
Thus a constant nonzero bracket with nonconstant a must pass both the Kummer-grade veto and the following explicit leading-coefficient test:
* No root multiplicity equals r.
* If there are two or more distinct roots, deg a is a multiple of r, and at least one root multiplicity exceeds r.
* More precisely, after a harmless normalization of R, a polynomial R exists with simple roots, containing every root alpha_i of a, and
  `a'/a = r(R'−1)/R`.
  At alpha_i one must have m_i=r(1−1/R'(alpha_i)); at every additional root of R one must have R'=1. If deg R≥2 then deg R=deg a/r.
This gives a finite linear-system test for the leading-coefficient differential obstruction, without any bound on deg Q. It is necessary, not sufficient for a Keller pair.

**Theorem 2.** If P(x,u)=(B(x)u+C(x))^r+D(x) with B nonzero polynomial, C,D rational functions, and P polynomial, a nonconstant B excludes every nonzero constant bracket. In particular every actual degree-two-in-u nonmonic P has no constant Keller mate (the leading coefficient square case reduces exactly to this family). More generally for F(z,u) monic and H(x),B(x),C(x) as below, the transformed x-only image is exactly B H' times the intrinsic image of F after substitution.

## 1. Kummer grade veto

Choose w with w^r=a in L=C(x)(w). At a nonconstant a, the extension is cyclic of degree r/d: it is at most r/d because a is a dth power, and the valuation of w at each root forces ramification index divisible by r/gcd(r,m_i); their lcm is r/d. Since C contains all roots of unity the extension is Galois, with w↦ζw, ζ ranging over the r/d-th roots of unity. (For constant a the same statement holds with d=r and L=C(x).)

In L((u^-1)) choose v=P^(1/r)=wu+O(1), and invert to express u as a Laurent series in v. The characteristic-zero derivation d/dx extends uniquely to L, whose constant field is C. At fixed v,
```
∂_x Q|_v = −g/P_u = −g/(r w) v^(1−r)+O(v^-r).
```
All coefficients of nonnegative v powers are constants. Therefore Q=[S(v)]_+ for a polynomial S∈C[v]; the omitted negative powers remain negative in u. The Galois automorphism sends v to ζv and preserves polynomial part, since it acts only on coefficients. Q is fixed. Expressing back in v, uniqueness of the nonnegative part forces S(ζv)=S(v). Hence only grades divisible by r/d survive, giving the stated polynomial part of S(P^(1/d)). If d=1 this is an honest polynomial in P and gives zero bracket. No primitivity restriction on the lower coefficients was used.

## 2. Exact leading differential

Let c be the coefficient of v^(1−r) in Q(v). Comparing the derivative gives c'=−g/(rw). The Galois rule on the entire Laurent series gives sigma(c)=ζ^(r−1)c=ζ^(-1)c; so R=wc∈C(x). Differentiate:
```
R'−(a'/ra)R=−g/r.
```
A rational pole of R cannot occur at an ordinary point, since its derivative has strictly greater pole order. At a root alpha of a of multiplicity m>0, a'/ra has residue m/r>0; if pole order h>0, the leading coefficient of the left side is proportional to −h−m/r, never zero. Thus R has no finite poles and is polynomial. At each root of a, R must vanish to remove the simple pole. Conversely every R∈rad(a)C[x] produces a polynomial left side (and R/w is a primitive of the corresponding leading differential). This is EXACT for the leading differential, without asserting existence of Q.

This also gives an eventual exact codimension of the allowed g from this gate: on polynomials of degree≤M for M≥max(deg rad(a)−1, floor(deg a/r)), only R of degree≤M+1 is possible, since a higher leading term cannot cancel unless deg R=deg a/r. The kernel is one-dimensional iff a^(1/r) is polynomial, otherwise zero. Writing d0=deg rad(a), the response subspace has dimension M+2−d0−kappa and codimension d0−1+kappa, where kappa=1 iff every m_i is divisible by r. These are merely necessary response-space bounds for the full Jacobian.

For g nonzero constant rescale R to make left side equal1. At a root where R has order≥2 (whether or not a also vanishes), the left side vanishes, contradiction. Thus R has simple roots. At a root alpha_i of a, evaluation gives (1−m_i/r)R'(alpha_i)=1, hence m_i≠r. At an extra root of R one gets R'=1. Comparing leading powers at infinity, either deg R=1 (at most one distinct root of a) or deg R=deg a/r. In the latter case if every m_i<r then deg R<d0, impossible. This proves all the listed tests. It also provides a finite algorithm: try R of degree 1 or deg a/r when the latter is an integer, enforce a R'−a'R/r=a by coefficient comparison.

For a=(x−alpha)^m, the leading differential alone passes whenever m≠r, with R=(x−alpha)/(1−m/r); the Kummer veto may still fail. With exactly two roots and deg a=2r, m_1+m_2=2r and both distinct from r, a suitably scaled R=(x−alpha)(x−beta) passes the differential exactly. So the differential test cannot be inflated to a general nonmonic exclusion; for example a=x^(2r) passes with R=x(x−1).

## 3. Exact rational-coordinate parameter transfer

More generally let P=F(H(x),z), z=B(x)u+C(x) with B nonzero polynomial, C rational, H nonconstant rational, and F monic in z of degree r≥2. Require P polynomial in x,u. Define the intrinsic image I(F) in C[h] to consist of h-only brackets J_(h,z)(F,W) for polynomial W. If polynomial Q(x,u) has x-only bracket g, its transport tilde Q to C(x)[z] obeys
```
J_(x,z)(F(H,z),tilde Q)=g/B.
```
Although the coefficients of tilde Q may a priori be rational, the monic Laurent argument applies over C(x): at fixed v=F(H,z)^(1/r), the nonnegative Laurent coefficients of tilde Q are constants. Thus tilde Q∈C[H,z] literally. Write tilde Q=W(H,z). Chain rule gives
```
g=B H' h(H), h∈I(F).
```
Conversely each such W gives a mate precisely when W(H,Bu+C) is polynomial in x,u. In particular when H,C are polynomial the full image is exactly B H' I(F)(H). The rational-chart polynomiality gate cannot be omitted.

## 4. Rational pure-power family and all nonmonic degree-two closure

Take P=z^r+D(x), z=B(x)u+C(x), D rational, P polynomial. If D constant, tilde Q descends to C[z] and bracket vanishes. Otherwise the previous transfer gives g=B D' h(D), and in the polynomial coordinates p=P,z,
```
Q= integral h(p−z^r) dz + C0(p)
```
with C0 polynomial; the integration is at fixed p. The highest z term has degree r deg h+1 and a nonzero CONSTANT leading coefficient whenever g is nonzero.

If B nonconstant, choose a root alpha. If C has no pole there, z is regular and D=P−z^r is regular, so B D' h(D) vanishes at alpha. If C has a pole, z has a pole at alpha while p=P remains polynomial/regular. Then the highest z term of Q has strictly higher pole order than every other term, since all its lower z coefficients are polynomials in p (regular). No cancellation can remove it, contradicting polynomial Q. Thus a nonzero constant g is impossible for nonconstant B. This completes the rational-shift family and does not rely on the differential test passing or failing.

For a general r=2 nonmonic P=a u²+b u+c, Theorem 1 forces a to be a square, otherwise any x-only bracket is zero. Write a=B² with B polynomial nonconstant and complete the square:
```
P=(Bu+b/(2B))²+c−b²/(4B²).
```
This is precisely the rational pure-power family, so no nonzero constant bracket exists. The proof is all-degree in Q and allows arbitrary poles of the rational shift; it does not prove JC beyond this subcase. For higher nonmonic degree, genuine mixed Laurent components remain.

## Three freshly inspected archive bridges

- [August cusp-residual gauge–Kummer parity filtration, THM-3894](https://github.com/eliottcassidy2000/math/commit/92d7ea68c7ca84bef0bac5d71fc8d7a54b4e47ca): earlier candidate kept odd/even Kummer passports. Here cyclic Galois invariance gives the exact grade filter r/d, before lower components.
- [August compiler-generator Laurent-weight no-polynomial-mate theorem, THM-3684](https://github.com/eliottcassidy2000/math/commit/9df9bc544bbe91cd2d49ccced04257ec7d4affd3): motivates retaining the actual polynomial source after a rational chart change. The leading z-pole is a new transparent closure in the pure-power chart.
- [September actual Laurent phase and amplitude repair](https://github.com/eliottcassidy2000/math/commit/2fde417be4c10c664d86cfc02ec836fd1c9d823f): warns that fractional powers and branch signs cannot be treated as integers. Kummer grade invariance and the separate rational-chart pole audit keep precisely those restrictions.

This links the two notions of monic descent and rational leading-coefficient ramification. The leading differential obstruction is scoped; the full nonmonic mixed-face Jacobian problem remains open.
