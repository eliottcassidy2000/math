# Two nonlinear degree layers in a planar Keller map force a shear

**Theorem.** Let F∈C[x,y]² with det DF=1 and normalize F(0)=0, DF(0)=I. If F−id has nonzero ordinary homogeneous pieces in at most two degrees, then a linear conjugacy puts F in the form (x,y+P(x)). This holds in arbitrary degrees under the two-layer hypothesis. Three nonlinear degrees already suffice for a nonshear (even for an automorphism), so the hypothesis is sharp for the shear conclusion. This does **not** settle the planar Jacobian conjecture.

This continues the archive's [single-face Keller cases](https://github.com/eliottcassidy2000/math/blob/ff418d0e7852180482d6c6fe7878b1d8c3c7139a/07-reflections/jc2-the-single-face-base-case-proven-quasihomog-keller-is-weighted-linear-deathstar-S110.md) by grading both nonlinear coordinates simultaneously. The [cut coboundary atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/2c1a6109d9763d242b3309514b338bb333469b2c/abstract-concepts/fermat-phase-quotient/cut-parity-coboundary-price.md) suggested the useful discipline: overlapping degree contributions are not free to cancel independently, because they come from the same two pieces. That is a heuristic transfer, not an identification of the problems. For general background on this normalization see [Johnston’s treatment of Keller maps](https://www.sciencedirect.com/science/article/pii/S0021869322002678/pdf#page=2). No priority claim for this special case.

## Homogeneous dependency

If nonzero binary homogeneous f,g of degrees d,e satisfy {f,g}=f_x g_y−f_y g_x=0, Euler's identities give d f dg=e g df. Thus g^d/f^e is a constant rational function, by characteristic zero. In equal degrees f,g are proportional. For coprime degrees, unique factorization implies f and g are scalar multiples of powers of one homogeneous linear form (compare the multiplicities on both sides of g^d=c f^e).

In particular, a homogeneous vector field H with det DH=0 is vR for a fixed direction v and homogeneous scalar R (the case with one zero coordinate is included). If also tr DH=0, then the derivative of R in direction v is zero, so R is a power of a linear form annihilating v.

## The only possible collision

Write F=id+H+K with degrees d<e, d≥2. Since det(I+A)=1+tr A+det A for 2×2 matrices, the five terms in det DF−1 have degrees
```
d−1, e−1, 2d−2, d+e−2, 2e−2.
```
Their coefficients are tr DH, tr DK, det DH, the polarized determinant, and det DK. Unless e=2d−1, the degrees are distinct: each term vanishes. By the dependency observation H and K are homogeneous shears. If their directions are independent, their respective annihilating forms are independent, so the polarized determinant is a nonzero scalar times the product of the derivatives of the two powers. Contradiction. Thus the shears have the same direction and combine. One isolated layer follows from the same dependency observation.

In the resonant case e=2d−1, the top equation det DK=0 allows a linear conjugacy with K=(0,P). Write H=(f,g). The remaining equations are
```
f_x+g_y=0,      {f,P}=0,      P_y+{f,g}=0.
```
If f=0, these force g_y=P_y=0 and give the claimed shear. Suppose f≠0. As gcd(d,2d−1)=1, the dependency lemma gives
```
f=c L^d,    P=b L^(2d−1),    L=αx+βy,    bc≠0.
```
* If β=0, absorb the nonzero α into c,b. Then f=c x^d and the divergence equation gives g=−cd x^(d−1)y+u x^d. The last equation is impossible: P_y=0 and {f,g}=−c²d² x^(2d−2)≠0.
* If β≠0, divergence gives g=−(cα/β)L^d+u x^d. Hence {f,g}=−cu d²β L^(d−1)x^(d−1). The last equation, after dividing by βL^(d−1), becomes b(2d−1)L^(d−1)=cu d²x^(d−1), impossible since L is not proportional to x and b≠0.

Therefore f=0. In the final shear chart the inverse is (x,y−P_total(x)).

## Sharpness

Compose the quadratic shears (x,y)↦(x+y²,y) and (u,v)↦(u,v+u²). The result
```
(x+y², y+x²+2xy²+y⁴)
```
has determinant one, identity linear part and three nonlinear layers of degrees 2,3,4. Its nonlinear vector field has no fixed one-dimensional image: its values at (1,0) and (0,1) already span the plane. That invariant rules out linear conjugacy to a shear. Thus the two-layer proof does not extend simply by allowing an extra collision.

## Addendum: a sum-free degree-support test with no layer-count bound

Write S={j−1 : the degree-j piece of F−id is nonzero}. If **S∩(S+S)=∅**, then F is linearly conjugate to a shear, even if S has many entries or the quadratic sums collide with one another. In fact the trace of D(F−id) is supported in S, and its determinant in S+S. They sum to zero, hence each vanishes separately. For example any map whose nonlinear degrees are all even satisfies the test: the shifted degrees are odd and all their pair sums are even. The two-layer theorem above also handles the actual resonance excluded by this test.

For completeness, here is a planar proof of the nilpotent-Jacobian step, related to the classical [Meisters–Olech analysis discussed by van den Essen](https://msp.org/pjm/1991/151-2/pjm-v151-n2-p11-s.pdf). Let H=F−id. Zero divergence gives H=(P_y,−P_x) for a polynomial P (integrate and adjust a one-variable term). Zero determinant now says P_xx P_yy=P_xy². If u=P_xx=0 then P_xy=0, and P is a polynomial in y plus an affine function; after subtracting the constant vector field this is a shear. Otherwise set r=P_xy/u, a rational function. Then P_xy=ru and P_yy=r²u. Compatibility of third derivatives gives u_y=(ru)_x and (ru)_y=(r²u)_x, whence
```
r_y = r r_x.
```

At a regular point with r=c, the line of direction (−c,1) has r=c identically wherever defined. Indeed along it the derivative of r−c is (r−c)r_x, with zero initial condition. The resulting local identity extends to the rational restriction on that line. If r=A/B in lowest terms were nonconstant, these lines would have infinitely many slopes; any two of different slopes meet at a common zero of A and B. There are only finitely many such points. On one fixed line, infinitely many of the other lines must therefore pass through the same point p. Every other characteristic line must also pass through p, since one missing p would meet infinitely many different lines of the pencil at distinct common zeros. Thus p=(a,b) gives r=−(x−a)/(y−b) as a rational identity.

Substitute this into u_y=(ru)_x. It gives (x−a)u_x+(y−b)u_y=−u, impossible for a nonzero polynomial by expanding in homogeneous terms about p. Hence r is constant. The vector (−r,1) is then in the kernel of Hess P everywhere, which makes its directional derivative of P constant. Consequently P is a polynomial in x+r y plus an affine function. Differentiating gives H equal to a shear vector field, since H(0)=0 removes the constant part. This argument is specific to the plane and does not imply that arbitrary higher-dimensional polynomial Jacobians with pointwise nilpotence have a constant invariant flag.
