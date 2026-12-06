# The trefoil in score and circulation space

**Result.** The four-vertex weighted tournament has a natural four-real-dimensional chart made from one score plane and one circulation plane. The locus where two marked views become identical is a three-line arrangement upstairs. Forgetting their order turns its spherical link into an actual trefoil. The binary corner which closes a named Hamiltonian path is a **different** measurement. The arithmetic calculation below finds a cubic Frobenius rotation which is invisible to the first discriminant test.

## 1. From six edges to a pair of planes

Orient the coordinate edges of \(K_4\) arbitrarily, with spokes \(i\to4\) for \(i\le3\). Regard a signed weighted board as a real edge flow \(f\). Write \(d=Bf\) for signed scores with the tail positive, and \(f_{\mathrm{circ}}=f-B^Td/4\). This is the orthogonal decomposition since \(BB^T=4I-J\). Set \(P=I-J_3/3\), and write \(y_i=f_{i4}\). In the three named views against the reference vertex define
\[
 s=P(d_1,d_2,d_3),\qquad c=P((f_{\mathrm{circ}})_{14},(f_{\mathrm{circ}})_{24},(f_{\mathrm{circ}})_{34})
   =Py-s/4,\qquad z_i=s_i+ic_i.
\]
Both \(s,c\) lie in \(U=\mathbf1^\perp\subset\mathbb R^3\). They are coordinates from orthogonal subspaces, not two choices of normalization of the same board. In the real circulation space, the zero-mean spokes identify the two-dimensional complement of the old triangle circulation. The remaining two real dimensions are the uniform spoke score and the old triangle circulation. This follows from the [orthogonal growth lemma and ghost-plane atlas](THE-RIGHT-ANGLE-CORNER-AND-THE-GHOST-CYCLE-PLANE.md).

The map onto \(U\oplus U\) is surjective: given \((s,c)\), choose \(y=c+s/4\), then give the old triangle signed scores \(u=3s/4-c\) by its gradient flow. Indeed \(s=u+Py\). This is a right inverse equivariant under all permutations of the three non-reference vertices. One can fix the two omitted directions to zero. Rezoning to sufficiently small weights, or scaling every weight by the same positive factor, does not lose the local construction.

## 2. Forgetting the labels creates the knot

Keep the unordered cubic
\[
 \prod_{j=0}^2(X-z_j)=X^3+AX+B,\quad
 A=-\tfrac12\sum z_j^2,\quad B=-z_0z_1z_2.
\]
Unordered roots give a homeomorphism \(U_{\mathbb C}/S_3\cong\mathbb C^2\), by Vieta and continuity of the multiset of roots. Pullback of the discriminant locus is the union of the three planes \(z_i=z_j\) (complex lines), each meeting a centered root sphere in a circle; these are Hopf fibers. Downstairs the discriminant is
\[
 D=-4A^3-27B^2.
\]
To see the knot without a topological identification by fiat, use \(u=A/3,\ v=B/2\), then \(D=-108(u^3+v^2)\). Its zero set is parametrized by \(u=-t^2,\ v=t^3\). For \(|u|^2+|v|^2=r^2>0\) there is one radius of \(t\), as \(r^2=|t|^4+|t|^6\). Both coordinates have fixed modulus and their arguments go around 2 and 3 times. Thus the link is \(T(2,3)\) on a marked torus in the coefficient sphere. The unordered configuration space of three distinct points in \(\mathbb C\) is the product of the centered one and a translation factor \(\mathbb C\); hence the fundamental group off the discriminant is \(B_3\). Near \(z_i=z_j\) fix the third root and the pair's sum. The quotient coordinate is \((z_i-z_j)^2\). A meridian lifts to a half-turn in the score and circulation differences and exchanges \(i,j\). Choosing two pairs gives noncommuting label transports. A sufficiently small fixed-score loop cannot perform this exchange: with the third root and pair's sum fixed, the difference only moves along a line, not around the origin. This supplies the nonnilpotent label transport sought in the [November audit](https://github.com/eliottcassidy2000/math/commit/942626a6e494611d6d377cd4c35cd3ef90e1fc9d), for weighted boards modulo relabeling, not ordinary arc flips. The [literal six-vertex flip-torus](https://github.com/eliottcassidy2000/math/commit/942626a6e494611d6d377cd4c35cd3ef90e1fc9d) instead has abelian winding and four two-lap sheets in pairs above each primitive slope; even the full path-cover profile stays fixed there. These are different spaces.

A compact Fourier formula: for \(\omega=e^{2\pi i/3}\), write \(z_j=\alpha\omega^j+\beta\omega^{-j}\). Then
\[
 A=-3\alpha\beta,\quad B=-(\alpha^3+\beta^3),\quad
 D=-27(\alpha^3-\beta^3)^2.
\]
The score/circulation split is **not** \(A\) versus \(B\). Both coefficients mix the planes. The quadratic retains a product of counter-rotating modes, the cubic their summed third phases, and the unsquared Vandermonde changes sign under reflection. On a real-root slice \((\alpha,\beta)=(\rho e^{i\theta},\rho e^{-i\theta})\), \(A=-3\rho^2,\ B=-2\rho^3\cos3\theta,\ D=108\rho^6\sin^2 3\theta\). Fixed radius is thus an exact phase experiment at fixed \(A\), not merely an analogy to rotating a triangle. An odd relabeling gives the Vandermonde sign, while even rotation can still travel three different labelings. This distinguishes, concretely, the measurements compared in the [July binary-form dictionary](https://github.com/eliottcassidy2000/math/commit/155aa2c595da4792e73d62ba75d22de7156b178d).

## 3. All eight binary tilings, with a counterexample to conflating seam tests

On an actual tournament, \(z_i=z_j\) iff \(u_i=u_j\) and \(y_i=y_j\): the linear map of the two differences has determinant one. The old triangle has distinct internal scores in the transitive case and all equal in the cyclic case. The three spoke signs have only two values. Consequently \(D=0\) **iff the deleted reference leaves a directed triangle**. The cusp \(A=B=0\) means that triangle is cyclic and all three spokes agree. This is a named local triangle test, not a test for an arbitrary cycle.

For the fixed spine \(1\to2\to3\to4\), the discriminant test is the free chord 13, and the closing test is the distinct chord 14. In order \(+++,\ ++-,\ +-+,\ +--,\ -++,\ -+-,\ --+,\ ---\) for signs of 13,14,24, the Hamiltonian totals by direct permutation count are \(1,3,5,5,3,5,5,5\). The last four are the discriminant-zero tilings, only \(-++\) is the cusp. Closing tilings are \(+-+,+--,--+,---\). Each of the four joint outcomes occurs twice. In particular two boards with 5 paths, namely \(+-+\) and \(--+\), both close the spine but only the latter has the singular rooted chart. The old closing-bit result survives unaltered: once the path and all the other free chords are named, the right-angle corner decides its closure. It does not decide sheet collision. At larger orders the same test applies on each restriction to a triple and its reference before gluing; applying it to full scores without subtracting external contributions need not work.

## 4. Six, twelve and twenty-seven test different returns

**Six, the signed rotation.** The March [trefoil/lattice experiments](https://github.com/eliottcassidy2000/math/commit/f30bb812779323d89df846a14c40f8aa10bbe767) and November [integral flow freeze](https://github.com/eliottcassidy2000/math/commit/228fa8278e3997e7e8dfe2d1b2709e57a691b43c) become literal on the centered ghost lattice \(L=\{(x_1,x_2,x_3)\in\mathbb Z^3:\sum x_i=0\}\). The trefoil Alexander module is the cyclic module with polynomial \(t^2-t+1\); \(t=-R\) on \(L\), with \(R\) the forward three-cycle, is an integral model, not just a match of eigenvalues. For instance \(e_1-e_2,R(e_1-e_2)\) form an integral basis. In the coefficient-plane Milnor fiber \(u^3+v^2=1\), the geometric monodromy is \((u,v)\mapsto(\omega u,-v)\), by continuing along the weighted rotations over a loop of the right-hand side. On the compact elliptic curve obtained by adding infinity it acts on \(du/v\) by \(-\omega\); the primitive sixth roots are the same two eigenvalues. This matches the [ghost contrast](THE-RIGHT-ANGLE-CORNER-AND-THE-GHOST-CYCLE-PLANE.md) \((-6,6,0)\) with a **signed** phase, not a new signed Collatz operation.

For the cyclic branched covers (distinct from the level-11 covers below), the old integral formula \(H_1=L/(t^m-I)L\) immediately yields
\[
 H_1(\Sigma_6)=H_1(\Sigma_{12})=\mathbb Z^2,\qquad
 H_1(\Sigma_{27})=(\mathbb Z/2)^2 .
\]
Indeed \(t^6=t^{12}=I\) but \(t^{27}=-I\). Replacing \(t\) by \(R\) incorrectly predicts two free generators at \(27\). For comparison, the period-12 [Chan–Pak fold](https://github.com/eliottcassidy2000/math/commit/09e249896df37c9d65feafe300497b232c52f646) really doubles six matched arms into a twelve-wide interval without creating a matched width-12 recursion. Both are exact reasons to record what kind of return occurred, not a transfer of a knot theorem to Hamiltonian coverage. The old [square-sum twelve repairs](TWELVE-REPAIRS-FIFTEEN-DUADS-AND-TWO-PORT-SEAMS.md) keep still another gauge (contact arms and omitted edges).

**Twelve, the projective sheet observer.** The [level-11 dessin](https://github.com/eliottcassidy2000/math/commit/dbaebbcb315ec00edb7f5d7870f04fef9ab351e1) represents the same \(B_3\) by integral shears \(U,V\), and acts on the 12 projective directions over \(\mathbb F_{11}\). One of the signed returns is \((UV)^3=-I\). It is trivial on directions and nontrivial on the 24 square-class rays; the [filled covers](https://github.com/eliottcassidy2000/math/commit/fd5ec53ae513c86b72777387cfec32a295eedec5) consequently have different integral first homology, \(\mathbb Z^2\oplus\mathbb Z/2\) versus \(\mathbb Z^2\). The finite order of the center on this observer does not identify the representation on marked roots with the shears. The mod-2 reduction of the shear representation gives the root-permutation model up to the choice of generators and frame: the nonzero 2-torsion consists of the three roots with \(Y=0\).

**Twenty-seven, the arithmetic sheet observer.** The centered numerator triple gives \(X^3-36X\) and \(j=1728\). Normalize by 6 to get roots \(-1,1,0\), and vary just the constant coefficient:
\[
 E_b:\ Y^2=X^3-X+b,\qquad b=0,1,-1 .
\]
Over \(\mathbb F_3\) all three cubics are separable with the *same* discriminant \(D=1\), since the derivative is \(-1\). For \(b=0\) all roots are rational; for \(b=\pm1\) no root is rational, and if \(r\) is a root then \(r^3=r-b\), so Frobenius rotates \(r,r-b,r+b\). The sign test misses the entire cyclic motion. The counts over \(\mathbb F_3\) are 4,7,1 since \(X^3-X=0\) for every base input. Over \(\mathbb F_{27}\), translate by a root of \(X^3-X+b\) to get \(E_0\); equivalently the traces \(0,-3,3\) all give \(a_{27}=a_3^3-9a_3=0\). All three have 28 points there. This is an exact example of two odd-count sheets merging at cubic extension, with a parity-even but nonidentity Frobenius. It does not require or imply a Collatz cycle.

There is a second, independent calculation on the archived [level-11 newform curve](https://www.lmfdb.org/EllipticCurve/Q/11/a/). Use \(y^2+y=x^3-x^2\). Its three 2-torsion addresses are roots of \(4x^3-4x^2+1\). Modulo 3 this polynomial has no root, so the existing Frobenius 3-cycle explains why full 2-torsion first appears at 27, and \(5\mapsto20\) there (\(a_3=-1,\ a_{27}=8\)). This spells out the sheet geometry behind the older [55 tower and level-11 Frobenius clock](https://github.com/eliottcassidy2000/math/commit/142e0cec740894800ae6863b4129d7fb253b232b). Compare the [level-27 Weierstrass thread](https://github.com/eliottcassidy2000/math/commit/56b517cb4aaefcf5d6362d4429002e4e386920c8): \(X_0(27)\) is \(Y^2=X^3-432\) in short coordinates and has \(j=0\), genuinely the same complex elliptic isomorphism class as the compactified cusp fiber, but not the \(j=1728\) centered starting triple. The equality of \(j\) is over characteristic zero and is not an assertion about reduction at 3.

## 5. Back to Collatz: what information is allowed to disappear?

The closest earlier structural connection is [THM-4482, ranks as tensions](https://github.com/eliottcassidy2000/math/commit/60dfaba2c95a5f1ccab5f2d6bcfe25ef9f2313af): adding a vertex potential changes edge weights by an exact difference, which telescopes on every closed cycle. The cycles detect what no bounded correction to the logarithmic rank can remove. This is a cut/circulation theorem on a state graph, not just a shared number. The [old rational three-cycle and the two Collatz words](https://github.com/eliottcassidy2000/math/commit/26a6363047730ca3e4759818f7ac576d72d4ed04) already separated equality of parity addresses from equality of integer trajectories. The [27 universal tunnel](TWENTY-SEVEN-UNIVERSAL-TUNNELS-AND-BALANCE.md) makes the parallel sharper: retaining a complete difficult finite prefix still allows an arbitrary odd unit tail. A certificate must retain the label permutation, or the actual future integer address, until the question being asked no longer distinguishes it. The supported conclusion is an obstruction to forgetting phase early, not a proof of global descent.
