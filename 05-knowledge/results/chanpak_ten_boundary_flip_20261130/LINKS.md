# A level-11 norm obstruction on every even triangular shell

**PROVED.** For every integer \(u\ge2\), the two neighbors of \(\binom{2u}{2}\) cannot both be represented by the actual level-11 Hecke norm
\[
                       Q(x,y)=x^2+xy+3y^2,\qquad x,y\in\mathbb Z .
\]
This holds for every Euclid–Euler index \(j\ge2\) upon putting \(u=2^{j-1}\). It constrains a proposed construction using this norm to read both *ordinary* path counts. The unrestricted tournament realization question has the separate obstruction proved in this session for a transitive module. The physical source of \(Q\) is the [ribbon identity \(H(T_m)=Q(a_{3^m},a_{3^{m-1}})\)](../artin_zeckendorf_aliquot_level11_20261130/COLOURS.md).

## Keeping the two factors changes the answer

Write \(A=u-1,\ B=2u+1,\ C=2u^2-u+1\). The desired pair is \(AB,C\). The gcd of \(A,B\) divides three. The discriminant of \(Q\) is \(-11\), and 3 splits in this quadratic field (the defining polynomial \(X^2+X+3\) has distinct roots modulo 3).

Every inert prime occurs with even valuation in a positive value of \(Q\). At an odd inert prime the form is anisotropic modulo that prime, so divisibility forces both coordinates to be divisible by it. At 2 the same argument uses \(Q\bmod2=x^2+xy+y^2\). Thus if \(AB\) is represented, every inert prime occurs to even order in **each** factor. For an odd prime \(p\ne11\), quadratic reciprocity gives \(({-11}/p)=(p/11)\). Also 2 is a nonsquare modulo 11. Consequently both \(A,B\) are either divisible by 11 or squares modulo 11: their nonsquare prime factors away from 11 have even valuation. Independently \(4Q=(2x+y)^2+11y^2\), so \(C\) must be square or zero modulo 11 if it is represented.

The squares with zero modulo 11 are \(0,1,3,4,5,9\). Requiring both \(u-1\) and \(2u+1\) to lie in that set leaves only \(u=1,2,4,5\bmod11\). At these residues \(C=2,7,7,2\bmod11\), respectively. This proves the theorem. The even upper index \(2u\) is essential: around \(\binom52=10\), both neighbors are norms, \(9=Q(3,0)\) and \(11=Q(-1,2)\).

In the centered convention \(F(n)=(n^3-n)/6\) for tetrahedral numbers, \(F(n)-F(n-1)=\binom n2\). Thus the obstruction applies at *every even-indexed gap between adjacent tetrahedral numbers*, including all perfect-number midpoints. Pollock's positive, bounded-summand representation problem uses the actual heights \(F(n)\). This calculation transfers an obstruction to a specific observer of their gaps. It complements the [small-edit theorem for Pollock shells and tournament rungs](../pollock_chanpak_small_edit_rigidity_20261127/README.md).

## Which primes obstruct the three simultaneous squares?

**PROVED.** The equations \(x^2=A,\ y^2=B,\ z^2=C\) admit an affine solution over \(\mathbb F_p\) for every prime \(p\) **except 3 and 11**. Consequently the triangular lattice supplies a second all-integer norm obstruction: \(AB,C\) cannot both be Eisenstein norms \(x^2-xy+y^2\). Here 3 ramifies, and any inert prime is \(2\bmod3\), so the individual positive factors \(A,B\), sharing at most the ramified prime 3, must each be zero or square modulo 3 if \(AB\) is represented. The upper norm \(C\) must also be zero or square there. The mod-3 obstruction rules this out.

For the prime classification, take \(p\ge43\). Over \(\overline{\mathbb F}_p(u)\) the three square classes \(A,B,C\) are independent by their disjoint simple zeros. Their multiquadratic extension therefore defines a geometrically connected smooth projective curve \(X\) of covering degree eight. Its five geometric branch points are the simple roots of \(A,B,C\) and infinity. The quadratic \(C\) has discriminant \(-7\), its values at both linear roots are 2, and the linear roots collide only at 3. Over infinity the two odd-degree factors ramify with the same local quadratic uniformizer. Every inertia group has order two, and each branch value contributes four to Riemann–Hurwitz. Hence \(2g-2=-16+20=4\). At most four geometric points lie over infinity. Hasse–Weil gives \(p+1-6\sqrt p>4\) for \(p\ge43\), so at least one rational point is affine. Below 43 the table gives one witness \(u\) wherever one exists. The replay tests every residue at 3 and 11. [Poonen, *Lectures on rational points on curves*, Hasse–Weil bound](https://math.mit.edu/~poonen/papers/curves.pdf)

| \(p\) | 2 | 3 | 5 | 7 | 11 | 13 | 17 | 19 | 23 | 29 | 31 | 37 | 41 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| \(u\) | 0 | none | 0 | 3 | none | 0 | 0 | 2 | 1 | 0 | 4 | 0 | 0 |

There is an elliptic reason the good prime 11 fails so completely. In characteristic different from 2,3,7 the seven character quotients of this cover are obtained by taking the square root of a nonempty product of \(A,B,C\). Only \(AC,BC,ABC\) yield genus one. Their differentials \(du/\sqrt{AC},du/\sqrt{BC},du/\sqrt{ABC}\) pull back to holomorphic differentials in distinct characters and span dimension three. The resulting map from \(X\)'s Jacobian onto the product of the three elliptic Jacobians is an isogeny: on cotangent spaces its pullback is an isomorphism. All three quotients have rational points at infinity. Integral Weierstrass models over \(\mathbb Q\) and their conductors are

| Cover | Model \(Y^2=\) | Conductor | \(j\)-invariant |
|---|---|---:|---:|
| \(AC\) | \(X^3-3X^2+4X-4\) | 112 | \(432/7\) |
| \(BC\) | \(X^3+4X+16\) | 448 | \(432/7\) |
| \(ABC\) | \(X^3+13X^2+72X+144\) | 21 | \(47^3/63\) |

The first two come from scaling \(u,y\) by the leading cubic coefficient. They are quadratic twists by \(-2\) through \(u\mapsto1/2-u\). For the third set \(u=1+1/v,\ W=yv^2\). This gives \(W^2=(3v+2)(2v^2+3v+2)\); now multiply \(v,W\) by six. The conductor values are FINITE-EXACT via Tate's algorithm in the replay. At 11 each curve has eight points, giving trace 4 each. Their trace sum is 12, so \(\#X(\mathbb F_{11})=11+1-12=0\), even after adding the points at infinity. Thus the norm-form calculation at level 11 genuinely leads to an elliptic quotient of conductor 21. It also explains the exceptional prime through three traces of other elliptic curves.

## Why a direct two-endpoint congruence filter lets some through

Define \(E_j=2^{j-1}(2^j-1)\). At 7 the local norm condition for a nonzero integer is even valuation. For sufficiency, modulo 7 the nonzero norm from \(\mathbb F_{49}\) is surjective and a representation of a unit has a nonzero partial derivative, hence lifts by Hensel. At 11 the local norm condition is that the unit after stripping all factors of 11 be square modulo 11. Indeed \(Q\) reduces to a square, any square unit lifts, and the field uniformizer \(\sqrt{-11}\) has norm 11.

* If \(j=2\bmod3\), then \(u=2\bmod7\) and \(8(E_j+1)=(4u-1)^2+7\) has 7-adic valuation exactly one. This is precisely the ramified discriminant of the other exact quadratic norm \(2u^2-u+1=N_{\mathbb Q(\sqrt{-7})/\mathbb Q}(1-u(1+\sqrt{-7})/2)\). Every three consecutive widths have this obstruction once.
* If \(j=1\bmod3,\ j>1\), then \(v_7(E_j-1)=1+v_7((j-1)/3)\), by \(2^3-1=7\) and binomial lifting. Otherwise \(E_j-1\) is a 7-unit. The upper endpoint is a unit at the other two residue classes. Hence both pass the direct local norm tests at 7 at density \(1-1/3-(1/3)(7/8)=3/8\).
* At 11, the only residues of \(j\bmod10\) where both endpoints can pass are 4,7,9. At 9 both are square units. At 4 and 7 the upper endpoint vanishes mod 11 and the lower is a square unit. In either class the unit part of the upper is square exactly half the time in natural density. Indeed \(2^{10}=1+93\cdot11\) identifies a single residue class of \(u\bmod11\) uniformly at all higher depths, and the derivative \(4u-1\) of the upper endpoint is nonzero for \(u=8,9\bmod11\). Thus the direct two-endpoint pass rate at 11 is \(1/5\).
* These tests are independent across exponent periods \(3\cdot7^a\) and \(10\cdot11^b\). Finite-depth counts follow by CRT. The exceptional sets needing further digits have density tending to zero. The joint direct pass rate at 7 and 11 is \(3/40\). Retaining the coprime factors away from 3 in the lower endpoint eliminates *all* the apparent survivors.

At \(j=61\), the lower endpoint has 7-adic valuation one and the upper is \(2\bmod11\), so each endpoint separately fails its own local test. The [three consecutive widths](../artin_zeckendorf_aliquot_level11_20261130/GATE_WIDE.md) therefore cannot all come from the norm even before imposing their common boundary.

## An equivariant orientation of the 21 Hecke ambiguities

The [four-colour same-ribbon observer](../artin_zeckendorf_aliquot_level11_20261130/FIBRES.md) identifies its surviving twofold ambiguities with unordered distinct pairs \(\{x,y\}\subset\mathbb F_7\). There is an intrinsic bit once the doubling action is retained:
\[
             e(x,y)=\left(\frac{y-x}{7}\right).
\]
It chooses one member of every pair because \(-1\) is nonsquare. It is invariant under translations and doubling. Indeed those operations reduce the choice to the two orbits of nonzero differences, \(1,2,4\) and \(3,6,5\). Negation exchanges them. Thus this is the unique compatible orientation up to global reversal. The affine group \(z\mapsto az+b,\ a\in\{1,2,4\}\), of order 21 acts freely and transitively on the 21 edges; multiplication by the primitive root 3 reverses every selected direction. In the ribbon datum for exponent 61, the ordered residues \((1,2)\) and \((2,1)\) receive opposite signs.

Here the loss of a sheet is an actual planar polynomial map. Over any field of odd characteristic,
\[
                (x,y)\mapsto (x+y,(y-x)^2)
\]
has Jacobian \(4(y-x)\). Off the diagonal it is étale and its two orderings remain in the same fiber. The sign above selects the sheet over \(\mathbb F_7\). The determinant varies and vanishes along the diagonal, putting this example outside the constant-Jacobian hypothesis in characteristic zero. In particular the measured nonzero local Jacobian does not provide a global tournament inverse. The [earlier planar Jacobian comparison](../session142_tournament_odd_spectrum_20261102/jacobian_bridge/PROOFS.md) treats integral divisibility of tournament response derivatives. There is a new application of the session's factorial law in precisely that direction. With the homogeneous cut fixed and the exterior orientation bits variable, take the unique multilinear integer interpolation of each width coefficient \(c_j\). Every vertex value is a multiple of \((j-1)!\). Integer Boolean Möbius inversion then makes every polynomial coefficient and every entry of its gradient divisible by that same factorial. In particular an integral two-coordinate polynomial map containing the fourth coefficient has Jacobian divisible by six. This persists along every individual arc derivative.

## The seven-colour torus, its missing potential, and the symmetry a flip must break

The oriented \(K_7\) above is the Paley tournament. In the triangular lattice put \(\omega^2+\omega+1=0\) and quotient by the kernel of \(\pi(a+b\omega)=a+2b\bmod7\). This is one of the two chiral [seven-colour triangular quotients in the Hadwiger–Nelson project](../session61_hadwiger_six_seven_20261025/hexagonal/RESULTS.md). The unit directions \(1,\omega,\omega^2\) map to the three square residues \(1,2,4\). Each edge is a unit edge of this *quotient torus*. The two elementary face shapes have ordered residues \((t,t+1,t+3)\) and \((t,t+2,t+3)\); their directed versions are cycles. These are 14 distinct triangles, since translating either shape gives an orbit of seven and the two shapes are not translates. The number of cyclic triples in this tournament is \(\binom73-7\binom32=14\), by counting transitive triples at their unique source. Thus these faces account for all the cyclic triangles. This quotient construction does not give a seven-clique of Euclidean unit-distance points. [De Grey and Parts on hexagonal plane colourings](https://arxiv.org/abs/2206.12635)

Assign the integer increment \(+1\) along each oriented arc and \(-1\) backwards. Around each consistently oriented geometric face its curl is \(+3\) or \(-3\). Modulo 3 it is therefore closed. It is not a gradient on the seven-vertex torus: seven successive unit steps \(+1\) close with period \(7=1\bmod3\). On the full triangular lattice the potential is \(a+b\bmod3\), since its change in each of the three positive directions is 1. The period map on \(\ker\pi\) is surjective. Its kernel has index 3, so the *least connected cover* of the torus carrying this potential has degree 3 and 21 vertices. Here least means its degree is minimal and every other potential-carrying connected cover factors through it. The torus has Euler characteristic \(7-21+14=0\). In the repository's separate [local Hopf curvature calculation](../local_hopf_roundable_wilson_20261126/README.md), the closed equatorial torus and its globally integrated Gauss equation obstruct an everywhere positive fixed-symmetry correction. Here the obstruction is a period of a closed edge cochain; the covering and its degree are computed explicitly. These arguments concern different invariants.

One consequence applies directly to ordinary paths. If a boundary and its cut have a common automorphism of order three, it acts trivially on the transitive receiver and freely on all Hamilton paths. Every width then has height divisible by three. At each even exponent \(j\), both \(E_j\pm1\) are nonzero modulo three. Hence a boundary retaining that order-three symmetry cannot produce even one of the full repeated endpoint profiles. In particular the Paley symmetry fixing a marked vertex survives replacing it by any transitive receiver. A correction using this seven-colour model must break that symmetry in the boundary or its cut. For two boundaries with a shared order-three symmetry, an arc reversal preserving it even forces the one-arc gain to be divisible by three.

Run `python3 LINKS_check.py` here for the mod-11 table, finite local densities, Paley faces and order-three periods. Run `gp -fq LINKS_curves.gp` for the elliptic quotient invariants. The infinite claims follow from the proofs above.
