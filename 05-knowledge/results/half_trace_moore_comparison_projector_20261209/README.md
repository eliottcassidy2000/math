# The half-trace is the missing Moore comparison projector

**2026-12-09.** Starts with the [dyadic elliptic overlap](../absolute_gluing_first_dyadic_overlap_20261209.md), the [half-lattice triangle atlas](../chanpak_49_443_half_lattice_angular_rails_20261203/README.md), the [odd/even and half-integer meshes](../rh_quartic_mesh_nine_fourths_parity_20261208.md), and the [second-orientation Petersen bridge](../second_orientation_petersen_65_20261209/README.md). Two new exact results: the hidden mixed class is a rank-one projector at the first finer residue in **both** endpoint lattices; and the same marked order and projector occur on a rank-two sector of the degree-two Moore graph, which embeds integrally at 2 in the cubic Petersen graph. [Executable check](replay.cjs).

## 1. “Just halves” is an index-two completion, not arbitrary halving

The two address rails \(2k,2k+1\) map by division by two to \(k,k+1/2\): the enlarged address line contains the original naturals and just the strict halves, not independent quarter choices. For two integer coordinates the corresponding sum/difference fold is
\[
 (x,y)\longmapsto (a,b)=((x+y)/2,(x-y)/2),\qquad
 x^2+y^2=2(a^2+b^2).
\]
Its image is exactly \(\{(a,b)\in(\tfrac12\mathbb Z)^2:2a\equiv2b\bmod2\}\). The even/odd input difference decides which common parity sheet is used. Independent choices of half status on the two output coordinates would not glue. This is a literal orthogonal identity about the *address lattice*. It does not say two strict half-integer **legs** make a half-lattice hypotenuse; that is impossible modulo 1. In the actual Pythagorean triangles with strict-half hypotenuse the primitive even leg is an even integer, as the [half-lattice atlas](../chanpak_49_443_half_lattice_angular_rails_20261203/README.md) proves.

The same synchronized half-extension occurs algebraically when \(\Xi^2=5\). The order \(R=\mathbb Z_2+\mathbb Z_2\Xi\) enlarges to \(O=\mathbb Z_2[(1+\Xi)/2]\); in the basis \(1,\Xi\) the numerators of both half coordinates must have the same parity. The enlargement is index 2. In the original elliptic algebra, the two anticommuting axes \(I,J\) satisfy \((aI+bJ)^2=-(a^2+3b^2)\). Thus the mixed terms cancel in the quadratic norm, a literal weighted Pythagorean identity. This does **not** make ordered products dispensable: their difference is where \(IJ\) is recorded, and gluing the endpoint reductions can hide its combination with lower degrees.

## 2. The mixed element is an actual projector one digit deeper

In the original order \(\mathcal A=\mathbb Z_2[1,I,J,IJ]\) with \(I^2=-1,\ J^2=-3,\ IJ=-JI\) set
\[
 U=(J-1)(I-1)=1-I-J-IJ,\qquad H=U/2 .
\]
The two endpoint lattices \(R\subset O\) are adjacent and stable. By the previous kernel computation \(U\) acts by zero on both mod-2 reductions, but represents a nonzero class in \(\mathcal A/2\mathcal A\). Hence \(H\) preserves both endpoints, but \(H\notin\mathcal A\). Direct trace and determinant give
\[
 \operatorname{tr}H=1,\qquad \det H=2,\qquad H^2-H+2=0 .
\]
Therefore **on each endpoint mod 2, \(H\) is a nonzero rank-one idempotent**. This is stronger than seeing \(U\ne0\bmod4\): division by the common depth gives a projector to one residue direction. The normalized \(\tau(U)=\tfrac12\operatorname{tr}(U)=\operatorname{tr}H=1\) is reading its rank, not averaging away a comparison. The next section identifies the selected directions explicitly.

There is a precise recovery from the unmarked lattice edge once its pairing is fixed. Put \(\mathcal E=\operatorname{End}(R)\cap\operatorname{End}(O)\). The earlier dyadic computation gives \([\mathcal E:\mathcal A]=2\), so \(\mathcal E=\mathcal A+\mathbb Z_2 H\). Since \(\mathcal A\) is self-dual for \(\tau(XY)\), \(\mathcal E^\vee\) lies in \(\mathcal A\). Its elements are the \(X\in\mathcal A\) such that \(\tau(UX)\) is even. Modulo 2 write \(\epsilon=J-1,\eta=I-1\). Multiplication by \(U\equiv\epsilon\eta\) kills the augmentation ideal in \(\mathbb F_2[\epsilon,\eta]/(\epsilon^2,\eta^2)\). Since \(\tau(U)=1\), \(\mathcal E^\vee\) is exactly the inverse image of that augmentation ideal. Thus \(\mathcal E/\mathcal E^\vee\simeq\mathbb F_2^2\), with classes \(1,H\). The induced pairing \(2\tau(XY)\bmod2\) is
\[
            \begin{pmatrix}0&1\\1&1\end{pmatrix}
\]
because \(H^2=H-2\). This form has just one isotropic line, spanned by \(1\). It forces \(\mathcal A\) to be the **unique self-dual intermediate lattice** for the half-trace pairing. Equivalently \(\mathcal A\) is the trace-integral part of \(\mathcal E\) with respect to \(\tau\), since \(\tau(H)=1/2\) and \(\tau(\mathcal A)\subset\mathbb Z_2\). Raw endpoint stability did not force the order; endpoint stability **and** the normalized integral pairing do. This is a small local reconstruction from the gluing data rather than a choice of basis after the fact.

## 3. Realize the same order in a marked Moore sector

Every diameter-two Moore graph of degree \(d\) has \(A^2+A=(d-1)1+\mathbf J\), where \(\mathbf J\) is the all-ones matrix. The two-step uniqueness statement proves this entry by entry. On the sum-zero subspace the polynomial \(t^2+t-(d-1)\) has odd discriminant \(4d-3\) and is separable mod 2. In particular **adjacency alone cannot give the nilpotent hidden direction**. At even \(d\) the polynomial mod 2 is irreducible; at odd \(d\) it splits. This is exactly the difference between \(C_5\) and Petersen. To recover the mixed direction requires an additional marked transport, not more powers of adjacency.

Label \(C_5\) cyclically. Put \(D=\mathbb Z_2[\zeta_5]\), the unramified quartic ring, and identify the sum-zero lattice of its five vertices with \(D\) by sending the \(j\)-th basis vector to \(\zeta_5^j\) and restricting to sum zero. This identification is integral since \(5\) is a unit and the kernel of evaluation is the constant line. The distance-one adjacency \(A\) acts by multiplication by \(\alpha=\zeta_5+\zeta_5^{-1}\); the distance-two adjacency \(B\) acts by \(\bar\alpha=-1-\alpha\), and \(\alpha^2+\alpha=1\). Let \(g\) be the marked relabelling \(j\mapsto2j\). It interchanges \(A,B\), and \(g^2\) is reflection \(j\mapsto-j\).

Take the **reflection-odd** rank-two lattice \(D^-=\{x:g^2x=-x\}\). With \(\beta=\zeta_5-\zeta_5^{-1}\), a unit since \(\beta^2=-3-\alpha\), it is \(O\beta\) for \(O=\mathbb Z_2[\alpha]\). On it \(I=g|_{D^-}\) squares to \(-1\). Put
\[
 \Xi=A-B=2\alpha+1,\quad \Xi^2=5,\qquad
 J=c\Xi,\quad c^2=-3/5,\quad c\equiv1\bmod4 .
\]
Such \(c\) exists in \(\mathbb Z_2^\times\), since \(-3/5\equiv1\bmod8\); its sign is fixed by the choice mod 4. Now \(J^2=-3\) and \(IJ=-JI\) exactly. The \(\Xi\)-halves \(\alpha=(\Xi-1)/2\), \(\bar\alpha=(-\Xi-1)/2\) are the geometric distance-one and distance-two reads. The rescaling \(c\) is **2-adic**, not a real Euclidean rotation.

For the two adjacent lattice marks, take \(v=\alpha^{-1}\beta\). Since \(g(\beta)=\alpha\beta\), one obtains \(I(v)=(2-\Xi)v\). Both \(Rv\) and \(Ov\), where \(R=\mathbb Z_2[\Xi]\), are stable. In the basis \((v,\Xi v)\) at \(R\) and \((v,\alpha v)\) at \(O\), direct evaluation gives
\[
 \left.H\right|_{R/2R}=
 \begin{pmatrix}1&0\\1&0\end{pmatrix},
 \qquad
 \left.H\right|_{O/2O}=
 \begin{pmatrix}0&0\\0&1\end{pmatrix}.
\]
At \(R\), it projects *onto* the seam line \(2O/2R\); at \(O\), it projects to the complementary line and kills \(R/2O\). This gives a concrete interpretation to the two independent residue reads: although \(U\) disappears in both, its divided projector reads complementary sides of their shared lattice edge. Replacing the marking \(j\mapsto2j\) by a different presentation requires transporting all of these maps together.

## 4. Degree three carries it through the Petersen incidence, not through its spectrum

View Petersen as the disjointness graph on two-subsets of the five sites. The incidence map is
\[
       Lf(\{i,j\})=f_i+f_j .
\]
On sum-zero vectors \(L^\top L=3\cdot1\), so the embedding splits integrally at 2 with left inverse \(\frac13L^\top\) on its image. For any such \(f\), summing over the three pairs disjoint from \(\{i,j\}\) gives \(2\sum_{r\notin\{i,j\}}f_r=-2(f_i+f_j)\). Thus the image is exactly the integral rank-four \(-2\)-eigenspace lattice (the Moore relation and trace give multiplicity four), and the marked rank-two comparison sector travels with it. This is an exact version of the earlier **five sites to ten pair slots** transition. It does not assert that all cubic Moore constructions carry a canonical \(I,J\), or that the \(-2\) eigenvalue detects them. On this eigenspace Petersen adjacency is scalar; the extra marked relabelling and the normalized trace carry the missing operation.

For [the absolute shtuka program](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85), this is a realizable local test with an exact target: specify a marked edge of lattices *and* a pairing, recover the unique self-dual comparison order, and check that the first divided mixed transition acts as the predicted pair of residue projectors. The finite Moore construction does not produce the global geometric correspondence or Weil positivity. It does show that the trace required after gluing is forced by the integral comparison, rather than by the visible vertex counts alone.
