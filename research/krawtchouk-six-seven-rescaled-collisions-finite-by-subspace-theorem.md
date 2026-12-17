# Only finitely many integral exceptions to the fixed six/seven shell bank

This advances [Hadamard's near-universal sieve](https://github.com/eliottcassidy2000/math/blob/29c17b5b1829211dd522993db04aca10fe51e6e9/research/krawtchouk-six-seven-bank-real-secant-plus-prime-powers.md): the last branch can occur in **only finitely many integer dimensions**, even before imposing the triangular-size or parity conditions. Consequently the single bank {0,1,6,7,m−1,m} works at every sufficiently large triangular order in the signed one-fault model of that work. The proof below is unconditional but ineffective. It neither proves that the remaining finite exceptional set is empty nor certifies an unsearched size. Earlier exact finite replays and prime-power tests are still useful.

## The two genuinely independent marks

The remaining case uses nonzero integral addresses u,v with u²≠v² and equal rescaled observations P₆(u)/u=P₆(v)/v and P₇(u)/u=P₇(v)/v, where P_r=r!K_r. Set H=u²+v², Z=uv, and write
```
A=15m−40, B=45m²−210m+184, C=−15m(m−2)(m−4),
D=21m−70, G=105m²−630m+784.
```
The septic equality gives Z²=H²−DH+G. For the degree-six equality, divide the difference of P₆(u)/u by u−v and clear uv. Before substitution its equation is
```
Z[H²+HZ−Z²−A(H+Z)+B]−C=0.
```
Using the first equation gives
```
(H−A)Z² + [(D−A)H+B−G]Z − C=0.
```
The two coordinates H and Z are essential: discarding either would leave only an approximation of the borderline strength for a one-coordinate argument.

## Leading sextic and simultaneous two-term expansions

If dimensions are unbounded, put t=1/m, h=H/m and z=Z/m. The inequality Z²≤H²/4 gives bounded h,z for all sufficiently large m (0≤h≤28 follows from D/m≤21 and G/m²>0). The normalized equations specialize at t=0 to
```
z²=q(h):=h²−21h+105,
(h−15)z² +(6h−60)z+15=0.
```
Eliminate z by squaring the affine equation after replacing z² by q. The leading polynomial is
```
Φ(h)=[(h−15)q(h)+15]²−(6h−60)²q(h)
    = h⁶−72h⁵+2100h⁴−31884h³+266220h²−1159200h+2055600.
```
It is irreducible modulo 13, hence irreducible over Q and has only simple roots. An exact certificate is provided below. In any infinite sequence we may pass to a convergent subsequence (h,z)→(h₀,z₀). Since h₀ has degree six, the coefficient 6h₀−60 is nonzero. At t near zero the same elimination gives a polynomial Φ_t depending analytically on t, with Φ_0=Φ. Simplicity gives a unique analytic branch h(t)=h₀+h₁t+O(t²); the linear equation after substitution gives z(t)=z₀+z₁t+O(t²). Both first derivatives are algebraic by implicit differentiation. Thus the **actual** integral data satisfy
```
H−h₀ m−h₁=O(1/m),       Z−z₀ m−z₁=O(1/m).
```

Also 1,h₀,z₀ are linearly independent over Q. If z₀=a+b h₀ with rational a,b, its square would equal h₀²−21h₀+105. Degree six forces equality of the degree-two polynomial coefficients, requiring b²=1, 2ab=−21, and a²=105, which are inconsistent. A relation not involving z₀ is excluded by degree six directly.

## Subspace theorem, then no persistent rational plane

Apply [Schmidt’s Subspace Theorem](https://annals.math.princeton.edu/1972/96-3/p06) to the integral vector (1,m,H,Z) and the four independent algebraic linear forms
```
x₀,   x₁,   x₂−h₀x₁−h₁x₀,   x₃−z₀x₁−z₁x₀.
```
Their product is O(1/m), while the vector norm is comparable to m. In particular the product is below norm^(−1/2) for all sufficiently large solutions of this branch. If a residual vanishes exactly, at most one m can give such a value because the corresponding leading slope is irrational. Thus the solutions lie in finitely many proper rational subspaces. An infinite sequence in one of them would satisfy some fixed nonzero rational equation α₀+α₁m+α₂H+α₃Z=0. Divide by m and let it grow. Independence of 1,h₀,z₀ gives α₁=α₂=α₃=0, and then α₀=0, a contradiction. This proof applies even to feasible integer (m,H,Z) obeying the displayed equations without imposing H,Z’s square-address origin. The final finite exceptional set is not made effective by this argument.

## Modular certificate and arithmetic transfers

Modulo 13 the ascending coefficient tuple of Φ is (1,10,6,5,7,6,1). Repeated powering and reduction gives the following remainders for X^(13^i), in increasing degree:
```
i=1     (1,3,3,3,9,11)
i=2     (7,5,1,6,2,6)
i=3     (9,11,1,5,2)
```
Subtract X in each row. The Euclidean remainder degrees against Φ are respectively (5,4,3,2,1,0), (5,4,3,2,1,0), (4,3,2,1,0). Consequently each gcd is a unit; there is no factor of degree 1, 2 or 3. A reducible sextic must have a factor of degree at most 3, completing the certificate.

[The triangular Pell shell theorem](https://github.com/eliottcassidy2000/math/commit/408682506e326e6cea2884fe11f1fd203d592d46) provides the nearest example where a single slope can genuinely recur. The [marked common-origin seam](https://github.com/eliottcassidy2000/math/commit/61b5e751eb5e430d6fb60914e49039a8f2b116d6) suggests keeping both marks in the same affine frame. The [nonlinear contact log split](https://github.com/eliottcassidy2000/math/blob/76b35c699018fb66a38adfe3ca4ec296b9ea75f2/research/mondrian-plane-contact-dual-slice-and-log-pythagorean-stability.md) similarly benefits from an actual paired coordinate rather than treating two scalars as independent. Here the two simultaneous small errors are what cross the Diophantine threshold. No effective finite search completion or Gilbreath wall result is asserted.
