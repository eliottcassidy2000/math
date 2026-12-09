# Marked modular triangles: the two orientations, the CRT sign, and Monster exponents

2026-12-09. A second test of the candidate arithmetic object, after the [Fermat three-sort metagraph](fermat_dessin_metagraph_harmonic_carry_20261209.md). The common object here is a system of three *based* inertia permutations on the same sheet set, with quotient and lifting maps. The Fermat triangle uses commuting translations; the modular triangle replaces them by a quarter-turn and a unit transvection. The tests give precise reconstructions and failure modes, not a proof of the Alpöge announcements.

## 1. Change the rule at the same three marks and a simple group appears

Put
\[
 S=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
 T=\begin{pmatrix}1&1\\0&1\end{pmatrix}.
\]
The modular triple is the projective image of \((S,ST,T^{-1})\), with product one. Reducing the very same matrices mod p for primes p≥5 gives orders (2,3,p). Their generated group is \(\mathrm{PSL}_2(\mathbb F_p)\): the powers of T give every upper transvection, conjugation by S gives every lower one, and Gaussian elimination generates \(\mathrm{SL}_2\). This uses the prime-field generation by the marked 1, not a choice of separate unrelated groups at the primes.

Here is the mechanism behind simplicity. The action on \(\mathbb P^1(\mathbb F_p)\) is faithful and doubly transitive, because the stabilizer of infinity contains all translations of the affine line. Translations form an abelian normal subgroup A of that stabilizer. Any nontrivial normal subgroup N of the full projective group is transitive: its orbits are blocks in a primitive faithful action. Thus the entire group is N times the stabilizer of infinity. In the quotient by N the image of A is normal, so its conjugates, which generate, give an abelian quotient. But the group is perfect: commuting a diagonal matrix diag(a,a^(-1)) with U(t) gives U((a²−1)t); some a²≠1 for p≥5, so all upper and lower transvections belong to the derived group. Hence the quotient is trivial. These are concrete structural reasons, not numerology about the group order.

Ordinary tournament automorphisms cannot realize this even-order action on one board. The pertinent archive construction is the [pointed projective atlas](torsion_ogg_sporadic_tournament_atlas_20261208.md), which keeps all rooted views and a determinant sign before taking a quotient.

### Exact rigidity and the two orientations

Every triple of exact orders (2,3,p) and product one *in this group*, with the three positions marked, is simultaneously conjugate to the modular triple by \(\mathrm{PGL}_2(\mathbb F_p)\). Proof: lift the first two elements to X,Y in \(\mathrm{SL}_2\) with trace X=0, trace Y=1 and trace XY=2. The lift of Y can be chosen first; the sign of X then fixes the trace of XY. XY is a nonidentity unipotent. General linear conjugation puts it in the form U(1). From X²=−I follows Y=−XU(1); its trace forces X's lower-left entry to be −1. Conjugate by an upper shear (which fixes U(1)) to eliminate the diagonal of X; determinant one forces X=−S, Y=ST.

Under conjugation by \(\mathrm{PSL}_2\), the single projective-linear orbit splits into exactly **two**. The centralizer of the simultaneous pair in PGL₂ is trivial: commuting with both upper and lower transvections forces preservation of both their marked fixed points and then forces unit multiplier. The determinant square class on the PGL₂ conjugator measures the split. Equivalently normalize \(XY=U(t)\) with a fixed eigenline at infinity. Determinant-one changes send t to a square multiple of t. Replacing the cusp generator by its inverse exchanges the two classes iff p≡3 mod 4. That is the same sign governing reversal in the prior Paley chart. This assertion concerns inner conjugacy and a marked order of the branch generators, not abstract isomorphism of unmarked groups.

## 2. Loss at two primes: a literal unramified missing sign

For odd squarefree N with k prime factors p≥5, the deck group of \(X(N)\to X(1)\) is
\[
 G_N=\mathrm{SL}_2(\mathbb Z/N)/\{\text{one common } +I\text{ or }-I\}.
\]
This convention is essential: by CRT the full center before quotient consists of *independent* signs. Surjectivity from the integral matrix group follows because at each field component elementary transvections generate, and the coefficient of an integral transvection can be chosen by CRT to act in just one component. There is an exact sequence
\[
 1\to(C_2)^{k-1}\to G_N\to\prod_{p\mid N}\mathrm{PSL}_2(\mathbb F_p)\to1.
\]
A tuple of individually projective pictures cannot see the lost relative signs. At 35, the matrix diag(6,6) mod 35 is +I mod 5 and −I mod 7, has determinant one mod 35, and is invisible in both separate projective charts but nontrivial in the combined cover.

This kernel acts freely on the **compact** curve. It meets no inertia subgroup: each marked local inertia of order 2 or 3 is still injected in each component, and the order-N cusp generator has product image of order N since its individual orders are the distinct factors of N. Outside these branch points all stabilizers are already trivial. Thus passing from full congruence level to independent projective levels loses a connected unramified cover of degree \(2^{k-1}\), not just a sign convention in an edge table. For 35 the compact genera upstairs and downstairs are 1393 and 697 by Riemann–Hurwitz with indices (2,3,35); equivalently \(1393-1=2(697-1)\). This provides a concrete acceptance test for any marked arithmetic gluing theory. A determinant or a separately projectivized prime flag cannot detect this gluing datum.

## 3. The noncommutative version of the three marginal calculation

For a connected finite regular cover of the sphere with three branch classes, choose based inertia groups H₀,H₁,H∞ in G. The dessin's cellular edge module over C is C[G], its vertices are C[G/H₀]⊕C[G/H₁], and its face module is C[G/H∞]. Since H₀ and H₂ of the compact oriented surface are trivial representations of dimension 1, the alternating cellular identity gives, for nontrivial irreducible V,
\[
 \mathrm{mult}_{V}H_1=\dim V-\dim V^{H_0}-\dim V^{H_1}-\dim V^{H_\infty}.
\]
The trivial multiplicity is zero. This recovers the three excluded character lines of the abelian Fermat model; in the noncommutative case it uses the chain complex rather than pretending the three coset marginals commute. Compare [Candelori's orbifold Chevalley–Weil treatment](https://sigma-journal.com/2018/071/) for the finer holomorphic version.

For the modular cover at p, use the augmentation representation V on \(\mathbb P^1(\mathbb F_p)\). It is irreducible since the action is doubly transitive (permutation commutant has dimension two by the two orbits on ordered pairs) and has dimension p. The order-2 matrix has \(f_2=1+\left(\frac{-1}{p}\right)\) fixed projective points; the order-3 matrix has \(f_3=1+\left(\frac{-3}{p}\right)\), by their discriminants. Their orbit counts are \((p+1+f_2)/2\) and \((p+1+2f_3)/3\); a cusp is one fixed point and one p-cycle. Each orbit count minus one is the dimension of the corresponding fixed space in V. Therefore
\[
 m_p:=\mathrm{mult}_{V}H_1(X(p),\mathbb C)=\frac{p+1-3f_2-4f_3}{6}=2g(X_0(p)).
\]
For the last equality, the invariant part under the point stabilizer B computes the homology of the quotient \(X_0(p)\) over C. The permutation module induced from B has just the trivial line and V, and the trivial summand contributes zero. Riemann–Hurwitz for the full cover gives \(g(X(p))=1+(p^2-1)(p-6)/24\), the same geometric transition across 6 as in the earlier triangle thread. The distinction between full level, a marked line, and the Fricke quotient matters: they are genuinely distinct views of the same tower.

## 4. An arithmetic rule for Monster prime exponents, not a construction of the Monster

Let \(\tau_p\) be the trace of Fricke on \(H_1(X_0(p),\mathbb C)\). Its +1 space is \(H_1(X_0(p)^+,\mathbb C)\), so the quotient has genus zero exactly when \(\tau_p=-m_p\). By [Ogg's original result](https://numdam.org/item/SDPP_1974-1975__16_1_A4_0/) this is the supersingular Frobenius fixed-point test. It is neither rational point torsion nor the ordinary genus of \(X_0(p)\).

[Duncan–Swisher, Theorems 1.1–1.2 and Remark 1.5](https://arxiv.org/html/2602.09135v1) prove a stronger arithmetic result for p>3: the Monster's p-exponent is the sum of three coefficientwise congruence depths, comparing the j-derived series to genus-zero levels \(p^+,p,p^2\) with their specified zero convention. Combining their formulas with the homology calculation yields the compact two-statistic expression
\[
 v_p(|\mathbb M|)
 =
 \mathbf 1_{\tau_p=-m_p}\,
 (1+2\mathbf 1_{m_p=0})\left\lceil\frac{12}{p-1}\right\rceil,\qquad p>3.
\]
Indeed on Ogg primes \(m_p=0\) exactly in the singleton supersingular case; their theorem gives three times the half-depth then and one times otherwise, and Remark 1.5 gives the half-depth. Off the Ogg locus the exponent vanishes. Examples: 5,7,13 have \(m_p=0\) and exponents 9,6,3; 11 has \(m_p=2\), \(\tau_p=-2\), exponent 2; 23 has \(m_p=4\), \(\tau_p=-4\), exponent 1. This does not cover 2 and 3 (the paper explicitly records discrepancies there), and neither this formula nor knowing the entire group order constructs the Monster or its character table. The graded representation in [Borcherds's moonshine proof](https://math.berkeley.edu/~reb/papers/monster/monster.pdf) is much richer.

The new relation to the existing metagraph is precise: a symmetry's *marked harmonic multiplicity* detects the ordinary-genus correction, a specified extra return operator detects the Fricke threshold, and genuine coefficient depth refines the yes/no prime test. Their roles are distinguishable, not a bijection among the old numerical fifteens.

## 5. An operational meaning for “recover the integers”

A modest construction retains a marked triangle of integral root subgroups. Over any commutative ring R use \(U_{ij}(a)=1+aE_{ij}\) in SL₃. Multiplication inside a root subgroup is addition of its parameter, and
\[
 [U_{12}(a),U_{23}(b)]=U_{13}(ab).
\]
Keeping the three parameter identifications and the unit markers therefore reconstructs the ring laws from composition and a two-stage commutator. This is a *framed* recovery. In each \(\mathbb Z/N\) it works verbatim and commutes with reduction, producing \(\widehat{\mathbb Z}\) from the coherent finite tower. The elements generated by the single marked translation 1 form the diagonal \(\mathbb Z\); admitting all compatible residues gives many more elements.

For projective addresses there is a nontrivial sharp separation from size. If \(\xi_N\in\mathbb P^1(\mathbb Z/N)\) is coherent over a cofinal divisibility chain, let \(b_N\) be the least \(\max(|a|,|c|)\) among primitive integral pairs lifting it. Each finite lift exists: choose a nonzero integral lift of c and use CRT to choose the lift of a avoiding the finitely many primes of c not dividing N; primes of c dividing N already do not divide a. Then \(\xi\) is rational iff the b_N are uniformly bounded. A bound leaves finitely many pairs; one pair occurs at cofinally many indices and hence realizes the entire address. Conversely an actual primitive pair is a uniform bound. Distinct pairs up to simultaneous sign with height at most B cannot have the same address even at one modulus N>2B²: their nonzero determinant would be a multiple of N, but has absolute value at most 2B². For rational addresses b_N therefore eventually stabilizes at the naive projective height, whose logarithm is the standard height in the four-point test. Finite congruence readouts alone do not bound b_N; each fibre at a fixed level contains rational points of unbounded height.

## Next test

Combine the genuinely nonabelian common frame of §2 with the filtered boundary data of the Fermat calculation and an adelic norm that interacts with it. A good definition must preserve the unramified CRT phase, the Fricke/graded Frobenius readout, and full contact-depth data before forgetting to scalar conductors. None of these reconstructions supplies the difficult global inequality. The executable target remains an independent effective small-section/nonvanishing theorem strong enough to bound the four-point height from its first-contact counting function, with the [explicit Fermat curve reduction](absolute_arithmetic_four_point_discs_and_fermat_cover_20261209.md) as a quantitative check.
