# Three sheets, three quadratic characters, and a rank-four Cullen–Woodall example

**Proved:** an arithmetic identification of actual fibers of the
three-dimensional Alpöge map with nonzero elliptic 2-torsion; a fixed-fiber
blindness to quadratic twisting; a Cullen–Woodall biquadratic field with
at least four independent rational directions on one elliptic curve; and
infinitely many mutually linearly disjoint fields from the same clock.
**Not claimed:** a theorem on the frequency of high analytic rank, an
infinitude of Cullen/Woodall prime terms, or a planar Keller conclusion.

## 1. Three sheets really are the nonzero 2-torsion points

Use the [Alpöge map and its tangent sweep, §3.4](https://arxiv.org/html/2608.00222#S3.SS4).
For the target (Y,X,1) in the original component order its tangency
polynomial and sweep multiplier are
~~~
f(w) = w³−2w²+Xw−2Y,      γ = f'(w)/2.
~~~
Given a short Weierstrass equation E: v²=u³+a u+b, put
~~~
w=u+2/3,     X=a+4/3,     Y=a/3+4/27−b/2.
~~~
Then f(w)=u³+a u+b. For a nonsingular E, every root is simple and γ≠0.
The reconstruction on this target is
~~~
x=1/γ,     y=w−γ,     z=(2−3xy−γ)/x².
~~~
Indeed, the sweep coordinates are γ=2−3xy−x²z and w=γ(1+xy);
the third component is γx=1. The remaining equations are precisely
the tangency equation above and the definition of γ. The reconstruction
and the map (x,y,z)↦w are defined over the base field, including at
finite residue fields of characteristic >3 with good reduction. These
give mutually inverse morphisms of the corresponding finite schemes,
since γ is a unit in the squarefree cubic algebra. Thus this is not
merely an equality of the generic cardinalities:
~~~
F⁻¹(Y,X,1) ≅ E[2] \ {0}.
~~~
This is the positive bridge. The negative one is equally precise:
E^(d): v²=u³+d²au+d³b has an **isomorphic** 2-torsion fiber over the same
base field, by u↦du. The twisting sign acts trivially on 2-torsion.
Consequently no invariant of the abstract finite Galois fiber alone
can see quadratic-twist rank. The isomorphism forgets the embedding
coordinates of the fiber and makes no assertion about the full
family of fibers over the target plane.

For a same-field example, E₁: v²=u³−u has [rank zero](https://www.lmfdb.org/EllipticCurve/Q/32/a/).
The published [Halbeisen–Hungerbühler–Shamsi Zargar example](https://doi.org/10.2989/16073606.2022.2058435)
with d=87636486 has rank three over Q. Both Jacobian fibers consist
of three rational points, with trivial Galois action, and the
three-element schemes are isomorphic. The dimension-three failure
is loss of properness in an étale polynomial map, not a dimension
count of Mordell–Weil directions. Dimension two is still open;
the repo's [mixed-weight quotient calculation](../../../01-canon/theorems/THM-4727-mixed-weight-torus-reduction-of-keller-maps-ramification-exponent-twisted-planar-jacobian-equation-and-the-dimension-profile.md)
identifies why this specific sweep mechanism needs a two-dimensional
quotient, not why every planar Keller map would be invertible.

## 2. Three independent twist channels supplied by the two-sign clock

Put M=n2^n, C=M+1, W=M−1. For every n≥4, both C and W are nonsquares,
and they are coprime. For W use W≡7 (mod 8). If C=s² and s is odd then
(s−1)/2 and (s+1)/2 are consecutive integers with product n2^(n−2).
The even one is at least 2^(n−2), while the odd one is at most n,
a contradiction for n≥5; at n=4 use C=65. Coprimality together
with the nonsquare conclusions makes their classes independent.

Thus K_n=Q(√C,√W) is biquadratic, with three nontrivial characters
labelled by C,W,CW. The rational Mordell–Weil group after tensoring
with Q decomposes into four character spaces:
~~~
rank E(K_n) = rank E(Q) + rank E^(C)(Q)
                        + rank E^(W)(Q) + rank E^(CW)(Q).
~~~
For each character, the isomorphism between E and its twist over
the corresponding quadratic subfield identifies its Q-points with
the eigenspace after tensoring. Character projectors give a direct
sum, independent of conjectures about analytic rank.

In the first full example n=4, K_4=Q(√65,√7); the three nontrivial
twist representatives are 65, 7 and 455. On E_d: v²=u³−d²u the
following points give at least four independent directions over K_4
after transporting back to E₁:
~~~
d=7:      (25,120)
d=65:     (−25,300), (−16,252)
d=455:    (−441,2352)
~~~
All are on their curves and nontorsion by Nagell–Lutz: their y²
cannot divide the discriminant 64d⁶, since 3 divides y but not d.
Different character spaces cannot cancel one another. To check the
two points on the 65 twist, use the full 2-descent Kummer homomorphism
with coordinates (u,u−65,u+65) modulo squares. At a zero factor use
the product of the other two factors at that root. The two images
are (−1,−10,10), (−1,−1,1), and their product is (1,10,10).
None equals the identity or the three 2-torsion images
(−1,−65,65), (65,2,130), (−65,−130,2). Those torsion images are
themselves nontrivial, so no 2-torsion point can halve and the
2-primary torsion is exactly E[2]; odd torsion maps to the identity.
The two displayed classes are therefore independent modulo torsion
and 2E(Q), implying independence over Q modulo torsion.

So the *same curve* has rank zero over Q and rank at least four over
K_4, while its 2-torsion fiber already splits over Q. The legitimate
common pattern is three nonzero elements of a binary plane. For
E[2] they are three labeled points; for Gal(K_n/Q)^∨ they are three
independent **eigenspace labels** (though only two group generators).
There is no canonical identification of either set with arithmetic
rank, or with the number of dimensions of the original ambient map.

### Infinite supply of disjoint fields, not prime terms

Extend the old [factor-planting CRT](../cullen_woodall_prime_certificate_and_sieve_barrier_20261127/README.md)
from divisibility to valuation exactly one. Take fresh odd primes
p<q<2p, beyond the primes that ramify in all previous fields; also
avoid any prescribed fixed modulus D. Bertrand's postulate permits
such a pair. Neither prime divides the other minus one. Set
L=lcm(D,p−1,q−1). First use CRT to take n₀≡0 mod L, n₀≡−1 mod p,
n₀≡1 mod q. Then n=n₀+Lpq t holds both exponent clocks fixed
mod p² and q² (the periods divide p(p−1) and q(q−1)).
Vary t modulo p and q to force
~~~
n2^n ≡ −1+p mod p²,      n2^n ≡ 1+q mod q².
~~~
The coefficients after dividing the respective congruences by p and
q are invertible, so CRT finishes the construction. Now p ramifies
in the C and CW quadratic subfields, q in W and CW; each nontrivial
subfield ramifies at one of these fresh primes. No nontrivial
subfield can be contained in the previous compositum. This constructs
an infinite sequence linearly disjoint successively from the previous
compositum. The construction plants factors and says nothing about
prime Cullen or Woodall values or the ranks in those further fields.

## 3. What the local data in Phillips's theorem can and cannot see

[Phillips, Theorem 1.1.1](https://arxiv.org/html/2205.09527v2) bounds
the average **analytic** rank of all elliptic curves over a fixed degree-d
number field, by (9d+1)/2 under modularity and GRH for their elliptic
L-functions. The bound is 37/2 for K_4. It is not an average of
the sparse family of base changes of E₁ as n varies and it gives
no vanishing-density conclusion for rank ≥3. The fixed-field
height and local asymptotic constants cannot simply be made uniform
by moving K with n. Ordinary or Dirichlet GRH is not the GRH
assumption in this theorem.

At a good prime of odd residue characteristic >3, the exact fiber
type is the cycle type of Frobenius on the three nonzero 2-torsion
points. There are 0,1,3 rational points on that fiber. With
a_q=q+1−#E(F_q), a_q is odd precisely when the fiber has zero
points; among the even traces the discriminant nonsquare/square
test distinguishes one/three points. On the degree-two residue
extension a transposition becomes the identity, while a 3-cycle
still has no fixed point. Thus a mod-2 trace alone is a strict
coarsening of this finite-sheet observable, and the signed trace
used in the explicit formula is not determined by the sheet count.

One can insert an exact local packet into Phillips's
finite-conditions framework (Theorem 4.0.5), without assuming it
changes the analytic rank bound. Among the q²−q nonsingular
short Weierstrass coefficient pairs, the counts at fiber sizes
3,1,0 respectively are
~~~
(q−1)(q−2)/6,     q(q−1)/2,     (q²−1)/3.
~~~
Count squarefree monic cubics of the three factor types, then divide
by q: translation, valid away from characteristic 3, gives exactly
one depressed cubic for each orbit of size q. The resulting
proportions are the coefficient-pair proportions **conditional on
good reduction**; in the local height count multiply by the good
reduction mass in Theorem 1.1.2. The proportions tend to 1/6, 1/2,
1/3, the cycle-type proportions of S₃. Across the rank example the
fibers are split at every such good prime, but the quadratic twists
change signed Frobenius traces (and can change global rank). A
conditional average-rank estimate for such a subfamily would need
its own trace averages and error terms, not only these local counts.

Replay: [check.py](check.py), [receipt](receipt.txt). The point
certificates, cubic lifts, finite-field census and CRT lifts are
checked with exact arithmetic.
