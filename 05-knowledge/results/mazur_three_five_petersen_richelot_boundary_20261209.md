# The 3→5 torsion threshold: Tate signs, Mazur's two branches, and Petersen kernels

2026-12-09. Continues the [balanced divisor Fano/Jacobian defect](balanced_p2qr_fano_carry_planar_jacobian_20261209.md), [integral Kummer comparison](absolute_shtuka_kummer_torsor_overlap_20261209.md), and [Petersen fifteen-card atlas](petersen_torsion_ogg_prime_roles_20261208/README.md). The following are three distinct mathematical mechanisms: the structure of rational elliptic torsion, arithmetic on the relevant modular curves, and finite genus-two kernel geometry. No additive representation conjecture follows from comparing their counts.

## 1. Why Mazur has two structural branches

If a rational elliptic torsion group has elementary divisors \(C_m\times C_n,\ m\mid n\), then the entire geometric subgroup \(E[m]\) is rational. A basis has primitive Weil-pairing value in \(\mu_m\), and Galois equivariance makes this value rational. Since the only rational roots of unity are ±1, \(m=1\) or 2. This explains **why cyclic and \(C_2\times C_{2k}\) are the only forms** without classifying their possible orders. [Mazur](https://www.numdam.org/item/PMIHES_1977__47__33_0/) supplies the difficult global cutoffs: \(n=1,\ldots,10,12\) in the cyclic case, \(k=1,2,3,4\) in the second. In particular one rational cyclic isogeny does not identify a rational generator of its kernel, and full geometric \(\ell\)-torsion is not full rational torsion.

The factor 2 in the old torus map now has a direct elliptic interpretation. For a split Tate curve \(E_Q=K^\times/Q^{\mathbb Z}\) in characteristic zero, its geometrically four order-dividing-two points are represented by \(1,-1,\sqrt Q,-\sqrt Q\). Thus
\[
 0\longrightarrow\mu_2\longrightarrow E_Q[2]\longrightarrow\mathbb Z/2\longrightarrow0
\]
is glued by exactly the Kummer square class of Q. The divisor-chart map \(z\mapsto z^2\) sees the \(\mu_2\) part; it is not the entire elliptic 2-kernel. Full local \(K\)-rational 2-torsion requires \(Q\in K^{\times2}\), not just a fixed rank or determinant. At residue characteristic 2 the unit-torus differential has the factor 2 and the étale-looking sign choice has a nonreduced special fibre. The marked lattice/extension is precisely what the [integral Tate boundary example](absolute_shtuka_integral_research_20261209/README.md) retains.

Even once \(E[2]\) is rational, lifting a point through doubling remains a separate condition: on \(y^2=\prod_{i=1}^3(x-e_i)\) it requires each \(x(P)-e_i\) to be a square, by [Bekker–Zarhin](https://arxiv.org/abs/1702.02255). All three rational 2-torsion points on \(y^2=x(x-1)(x+1)\) fail this test, hence no rational 4-torsion. On \(y^2=x(x+1)(x+4)\) the point \((2,6)\) doubles to \((0,0)\) and has order four. The same complete rational 2-kernel can have different rational lifts.

## 2. A genuine 3→5 modular transition, with explicit arithmetic

Fix full ordered 2-torsion and a nonzero point of order p, up to elliptic isomorphism, for an odd prime p. This is \(X_1(2,2p)\) after compactification: a point of order \(2p\) and an independent 2-point determine a basis of the 2-kernel and an order-p point, and conversely these data recover the marked level.

Over \(X(2)\) the degree is \(d=(p^2-1)/2\), from nonzero p-vectors modulo simultaneous sign. The image of \(\Gamma(2)\) modulo p is all of \(\mathrm{SL}_2(\mathbb F_p)\), since upper and lower transvections with even integral entries give every transvection over \(\mathbb F_p\). Thus the cover is connected. The projective \(\Gamma(2)\) has no elliptic points and its three cusps have uniformizers with monodromy conjugate to the projective image of \(T^2\). Such a transvection fixes \((p-1)/2\) nonzero classes on the fixed line; every other class is in a p-cycle. There are \(p-1\) total cycles per cusp, and no other branch contribution. Riemann–Hurwitz gives
\[
 g(X_1(2,2p))=1+\frac{(p-1)(p-5)}4.
\]
So the first three odd-prime cases are genus 0 at p=3, genus 1 at p=5, and genus 4 at p=7. **This is an actual 3→5 threshold when the three rational 2-points must all survive.** It does not by itself prove that the genus-one curve has no noncuspidal rational point.

The arithmetic can be checked explicitly:

* **At 3, existence.** \(E:y^2=(x+4)(x+9)(x+36)=x^3+(7x+36)^2\) has full rational 2-torsion, and \((0,36)\) is a flex, hence has order 3. At the two good primes 7 and 11 direct finite counts are both 12, so prime-to-residue-characteristic torsion injection gives exact rational torsion \(C_2\times C_6\).
* **At 5, nonexistence with full 2.** [The \(X_1(2,10)\) model](https://math.mit.edu/~drew/X1/X1_2_10.txt) is \(y^2=x^3+x^2-x\). In the standard two-isogeny descent for \(y^2=x(x^2+ax+b)\), the square class of x (value b at the zero 2-point) is supported on signed squarefree divisors of b, and \(2^{\mathrm{rank}}\) is the product of the two class-image sizes divided by four. Here \(b=-1\), so the first image is \(\{1,-1\}\); the partner is \(y^2=x(x^2-2x+5)\), where the positive quadratic forces \(x\ge0\) and the image is \(\{1,5\}\). Rank is zero. Counts at good 3 and 7 are both six, so exactly the points at \(x=0,\pm1\) and infinity are rational. All are cusps by the [modular model and cusp calculation of Kamienny–Najman](https://arxiv.org/pdf/1103.5906#page=4), notably their Theorem 9. This excludes \(C_2\times C_{10}\) without reusing the full Mazur list.
* **Another boundary, 2×12.** The same source gives \(X_1(2,12):y^2=x^3-x^2+x\). Its first class image is trivial (b=1, x nonnegative). Its partner \(y^2=x^3+2x^2-3x\) has image \(\{1,-3,-1,3\}\), with the classes −3 at the marked 2-point, −1 at \((-1,2)\), and 3 their product. Thus rank is zero. Counts at good 5 and 7 are both eight, and there is a unique rational point of order two. The two order-four points \((1,\pm1)\) are not doubles: \(x(2P)=1\) forces \(u+u^{-1}\) to be 0 or 4 for the nonzero rational \(u=x(P)\), by the duplication formula \((u^2-1)^2/[4u(u^2-u+1)]\). Both values give nonsquare quadratic discriminants. Thus the four obvious points are all rational points, and all are cusps by the cited cusp classification (including infinity). This shows separately why some seemingly reasonable combinations of odd torsion and a deeper dyadic lift fail.

## 3. From three finite roots to five: what Petersen edges really control

An elliptic split cubic has three finite branch roots; its three nonzero geometric 2-points are the pairs with the marked infinity. For a squarefree quintic \(C:y^2=f(x)\), keep infinity and its five finite Weierstrass points. Geometric \(J_C[2]\setminus0\) consists of the fifteen unordered duads among the six branch points (the even-subset description modulo the full set). Distinct duads are orthogonal for the Weil pairing exactly when disjoint. The maximal isotropic kernels are partitions of the six into three duads, giving degree-four \((2,2)\)-isogenies of principally polarized surfaces. For the genus-two target, nonvanishing of the Richelot determinant is an additional condition; see [Yan](https://jtnb.centre-mersenne.org/item/10.5802/jtnb.1259.pdf#page=3).

The ten duads not using infinity are the Petersen vertices. **Every Petersen edge is one of the fifteen kernels:** its two disjoint finite duads leave a fifth point, which pairs with infinity. No labels imported from Mazur's list are needed. This identification is Galois-equivariant, so a rational choice means a fixed edge, not an edge merely seen in the graph. An edge can be fixed even if its two end vertices are exchanged.

Let \(f_1,f_2\) be the numbers of linear and irreducible quadratic factors of the quintic. The number of nonzero rational 2-torsion points is \(f_1+\binom{f_1}2+f_2\), counting stable duads with infinity, rational pairs, and quadratic pairs. Rational kernels are counted differently: choose a rational fifth finite point; on the remaining four, ask for a stable pairing. This gives the complete table:

| Factor degrees | Rational nonzero 2-points | Rational maximal isotropic kernels |
|---|---:|---|
| 5 | 0 | 0 |
| 4+1 | 1 | 3 for V₄, 1 for C₄ or D₈, 0 for A₄ or S₄ |
| 3+2 | 1 | 0 |
| 3+1+1 | 3 | 0 |
| 2+2+1 | 3 | 3 if the two quadratic fields agree, otherwise 1 |
| 2+1+1+1 | 7 | 3 |
| 1+1+1+1+1 | 15 | 15 |

Indeed \(S_4\) acts on the three pairings with kernel its double-transposition Klein group. In the transitive quartic case the images are trivial, a transposition group, or transitive according to the listed groups. With two quadratics the Galois swaps are synchronized iff the splitting fields coincide, and a single swap fixes just one pairing. With a cubic and one point removed, any residual triple orbit forces a 3-cycle on the three pairings. The other two rows follow by counting the omitted rational letters.

**Same rational torsion, three different edge counts.** Take the following squarefree quintics, all with a root at 0 and an irreducible quartic. In each case \(J_C(\mathbb Q)[2]\simeq C_2\).
\[
\begin{array}{c|c|c}
 f(x)&\text{quartic Galois group}&\text{fixed Petersen edges}\\\hline
 x(x^4-x-1)&S_4&0\\
 x(x^4-2)&D_8&1\\
 x\big((x-1)^4-10(x-1)^2+1\big)&V_4&3
\end{array}
\]
For the first, irreducibility mod 2, irreducible resolvent \(z^3+4z-1\) and discriminant −283 certify \(S_4\). For the second, Eisenstein and adjoining i to the real quartic root field give splitting degree 8. For the last, before shifting, the roots are \(\pm(\sqrt3+\sqrt2),\pm(\sqrt3-\sqrt2)\), with reciprocals recovering both square roots, so the splitting group is biquadratic. The surviving kernels in the second and third examples are nondegenerate Richelot kernels: with the pair \(\{0,\infty\}\) represented by \(x\), the determinant of the three factor rows vanishes exactly if the other two monic quadratics have the same constant term. For the second they have opposite nonzero constants, and after the shift by 1 in the last example the two products of roots differ in each of the three pairings. Thus these examples distinguish 0,1,3 actual Richelot maps with distinct rational kernels, not only 0,1,3 geometric names. Different kernels are not a claim of distinct target isomorphism classes.

## 4. Platonic and additive geometry: where the same edges can be used

The finite five-label action has a second exact meaning. An edge \(\{ij,lm\}\) names the icosahedral double transposition \((ij)(lm)\) in \(A_5\); the fifth label is marked as fixed. Thus the fifteen edges index the fifteen order-two rotational axes (opposite-edge pairs) of the icosahedron or dodecahedron, with the same triple over each omitted letter as in the Richelot picture. In the modular triangle \( (2,3,p)\), p=3 gives the tetrahedral \(A_4\) and p=5 gives the icosahedral \(A_5\), with p=7 on the hyperbolic side. This is a geometrical 3→5 passage by marked inertia; the full-2 arithmetic genus comparison of §2 is a distinct test on the tower.

For regular faces of size a and vertex valence b, positive angular defect is \(1/a+1/b>1/2\), giving the five Platonic Schläfli pairs (3,3),(3,4),(4,3),(3,5),(5,3). Equality gives the three regular Euclidean tilings (3,6),(4,4),(6,3). Fermat's polygonal problem concerns sums of values of quadratic polygonal sequences. Pollock's tetrahedral problem concerns five slots of a cubic sequence, obtained by summing triangular numbers, as in [Pollock's original project](https://makingscience.royalsociety.org/items/ap_32_15/unpublished-paper-on-the-extension-of-the-principle-of-fermats-theorem-of-the-polygonal-numbers-to-the-higher-orders-of-series-whose-ultimate-differences-are-constant-with-a-new-theorem-proposed-applicable-to-all-the-orders-by-frederick-pollock). The angular classification and the passage from a quadratic to a cumulative cubic do not prove a representation theorem.

There is nonetheless an exact Petersen interaction for any five proposed summands \(t_1,\dots,t_5\), including five tetrahedral values. Label the edge \(\{ij,lm\}\) by the signed contrast \(t_i+t_j-t_l-t_m\), up to sign. Then
\[
 \sum_{\text{15 Petersen edges}} (t_i+t_j-t_l-t_m)^2
   =15\sum_{i=1}^5(t_i-\bar t)^2.
\]
For each omitted letter, the three pair contrasts are the three centered orthogonal Hadamard coordinates on the other four; their squared sum is four times the sum of the four squares less the square of the four-value total. Summing this over the five omissions gives the identity. Thus the same graph really organizes *all disjoint pair comparisons* of a five-slot sum, while forgetting the common total. This is a variance certificate and a possible ingredient for a signed minor-arc bound; it is not an upper cutoff for Pollock. On the other hand the fixed-edge table in §3 really detects rational isogeny kernels. The useful common structure is the arrangement of comparisons, not equality of the problems.
