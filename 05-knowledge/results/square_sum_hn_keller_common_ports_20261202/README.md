# Common middle states: square-sum repairs, a unit-distance spindle, and a Keller line test

The [square-sum/Chan–Pak comparison](../square_sum25_chanpak23_renewal_20261202/README.md) separates reaching a height from renewing its witness: the \(23\to25\) and \(25\to27\) flips exist separately, but there is no common 25 board. Here is a concrete unit-distance analogue and a positive local-to-global criterion for planar constant-Jacobian charts. This continues the [unit-port and contact-fold work](../chanpak_hadwiger_planar_folds_20261122/README.md), [finite Keller interpolation](../chanpak_planar_prime_ports_20261123/README.md), and [dyadic shadows and exact hinges](../chanpak_jacobian_unit_hinges_20261128/README.md).

## In the spindle, every one-terminal projection passes

For two gadgets on a shared boundary \(B\), write \(S_L,S_R\) for their sets of extendable assignments on \(B\), with all names and colors fixed. The pieces glue if and only if \(S_L\cap S_R\ne\varnothing\). Checking those sets separately, or comparing the marginal set at each one of the terminals, is not enough. This is exactly the finite operation used at the middle count in the two-flip proof; for square-sum it is a set of actual spanning path edges or marked ends, depending on the repair rule.

The standard Moser spindle gives an exact unit-distance model on one fixed geometry. Put \(o=0\), \(p=(\sqrt3,0)\), \(q=(5\sqrt3/6,\sqrt{33}/6)\), so \(p,q\) are distance one apart and both have length \(\sqrt3\). For each \(t=p,q\), place the two diamond interior vertices at \(t/2\pm Jt/(2\sqrt3)\), where \(J\) rotates by 90 degrees. They are unit distance from each other and from both \(o,t\). In a three-coloring each diamond forces its two outer tips to have the same color.

Take \(B=(o,p,q)\). One piece is the two diamonds, with allowed boundary assignments \((a,a,a)\), three possibilities. The other is the edge \(pq\), with \(o\) unrestricted, eighteen possibilities. Every single terminal takes every color in each piece, but the joint assignments are disjoint. This is a marked model of compatibility failure, not a new plane chromatic bound; it uses genuine Euclidean contacts, not merely bipartiteness of a flip graph.

There is a distinction from the global finite-test method for fixed-color plane coloring: restrictions of a proper coloring to nested subgraphs are always proper. For a countable nested union at fixed \(k\), König's lemma therefore turns nonempty coloring sets at every level into a compatible coloring. Deleting the latest vertex from a square-sum spanning path need not yield a spanning path. Reversing a flip returns to its input but need not return to an eligible previous baseline. Those are exactly the transition conditions that have to be specified rather than imported from compactness.

## A sharp one-line contact certificate in the planar Keller setting

**Theorem.** Let \(F:\mathbb R^2\to\mathbb R^2\) be polynomial of degree at most \(d\ge2\), with \(\det DF=1\). Mark an affine line of unit direction \(u\). If for \(2d-1\) distinct bases \(x\) on that same line the segments \([x,x+u]\) are still unit length after \(F\), then in oriented orthonormal coordinates and with suitable origins, \(F\) is a shear
\[
(s,t)\mapsto(s+P(t),t).
\]
In particular its complexification has a polynomial inverse. The contact threshold \(2d-1\) is sharp for this conclusion.

**Proof.** On the marked line, the vector increment \(G(s)=F(x_0+(s+1)u)-F(x_0+su)\) has degree at most \(d-1\). Hence \(\|G(s)\|^2-1\) has degree at most \(2d-2\). The distinct zeros make it the zero polynomial, and a real polynomial vector of constant norm is constant (its leading coefficient would have positive squared norm otherwise). A polynomial whose unit difference is constant is affine on that line. The complexified restriction is then injective on a complex affine line. [Gwoździewicz's one-line theorem](https://arxiv.org/abs/alg-geom/9305008) applies to the complexification, with constant nonzero Jacobian, and makes it a polynomial automorphism. Choose oriented isometric frames so that \(F(s,0)=(s,0)\). The second coordinate is then divisible by \(t\); because a coordinate of an automorphism is irreducible over \(\mathbb C\), it must equal \(ct\) for a nonzero constant \(c\). The determinant condition and the given line restriction force \(c=1\), and then the first coordinate is \(s+P(t)\).

For sharpness, use determinant-one automorphisms
\[
F(x,y)=\left(\frac35x,\frac53y+P(x)\right),\qquad
P(x+1)-P(x)=\frac85\,T_{d-1}(x).
\]
A real polynomial \(P\) of degree \(d\) exists by triangular inversion of finite differences on monomials. Here \(T_{d-1}\) is the Chebyshev polynomial. The unit contacts in the horizontal line are exactly the \(2d-2\) distinct roots of \(T_{d-1}(x)=\pm1/2\) in \((-1,1)\), by its cosine formula. The map does not preserve every horizontal unit segment, so it does not have the asserted isometrically normalized shear form at the tested line. This is sharpness for the contact conclusion, not evidence of a Keller counterexample: these examples are invertible by construction.

### Two directions versus three on the triangular lattice

Apply the same sampling criterion on a line in a second unit direction \(v\) nonparallel to \(u\). The two constant increments along the tested lines force the normalized shear to be linear: on that second line the transverse coordinate varies, so \(P(t+v_y)-P(t)\) must be constant. In the first frame the possible shears are \(s\mapsto s+\lambda t\), with
\[
\lambda=0\quad\hbox{or}\quad \lambda=-2v_x/v_y
\]
by preserving the length of \(v\). The second option is distinct unless the two directions are orthogonal. A third direction, distinct up to sign from both, rules it out. For the triangular lattice take \(u=(1,0)\), \(v=(1/2,\sqrt3/2)\), and the third direction \(v-u\). The nonzero shear \(\lambda=-2/\sqrt3\) preserves every contact in the first two directions and sends the third length from 1 to \(\sqrt3\). Thus two fully consistent propagation tests may still miss the contact that makes an elementary triangle close.

This supplies a transferable lesson for the seed problem: identify a physical family of tests with a **degree or state bound** that upgrades agreement to an exact interface. The Keller certificate supplies such a bound for a polynomial map preserving marked contacts, not for arbitrary Keller maps. The spindle supplies an explicit failure of separate boundary tests, not progress on the six-versus-seven coloring question. Neither claim fills any Chan–Pak height. The replay verifies the spindle, the sharp test examples, and the third-direction failure independently.
