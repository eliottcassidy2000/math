# Moving branch pairs, growing elliptic quotients, and coloring the branch values

## Three compatible maps grow to any prescribed number

**PROVED over Q.** Put
\[
 D(t)=(t^4+1)(t^4-6t^2+1)(t^4+6t^2+1),\qquad E_6:y^2=x^3-36x .
\]
The smooth genus-five curve \(C_0:w_0^2=D(t)\) supplies three independent maps to \(E_6\) over Q, obtained from three independent points of the \(D(t)\)-twist. Start with these actual maps. To add \(m\) independent maps, put \(s=t^2\) and take the normalized common pullback
\[
 X_m:\quad w_0^2=D(t),\qquad w_i^2=(s-6i^2)(s+6i^2),\quad 1\le i\le m .
\]
Every added double cover of the **same \(s\)-line** has just two rational branch values, \(\pm6i^2\), and is itself rational (its smooth conic has a rational point at infinity). The same common pullback retains all three old maps. [Prior construction and failure of the square pullback](../compatible_elliptic_copies_odd_socket_20261130/README.md) · [Halbeisen, Hungerbühler and Shamsi Zargar, rank-three family](https://doi.org/10.2989/16073606.2022.2058435)

In the \(t\)-coordinate take the \(i\)th new map
\[
 f_i:X_m\longrightarrow E_6,\qquad
 (x,y)=\left(t^2/i^2,\;t w_i/i^3\right).
\]
Its cubic equation is the defining quartic identity. Rational maps from a smooth projective curve to an elliptic curve extend to morphisms. The pulled-back invariant differential \(dx/(2y)=i\,dt/w_i\) is nonzero. Changing the sign of \(w_i\) negates this differential, fixes the other new differentials, and fixes the old three. The three original forms on \(C_0\) can be read directly from the [rational quotient maps](PULLBACK.md). Up to nonzero rational factors they are \(t\,dt/w_0\), \(t^3\,dt/w_0\), and \((t^4-1)\,dt/w_0\); these remain independent under finite pullback in characteristic zero. Equivalently, a rational linear dependence of the forms would give an integer combination of the corresponding maps with zero differential. It would be constant, and anti-invariance forces such a constant to be 2-torsion. This contradicts independence of the three sections. All the forms belong to the rational vector space of global differentials, so any nonzero minor certifying independence stays nonzero after extension to C. These signs therefore prove that the map from the Jacobian surjects onto \(E_6^{m+3}\) over Q, as its differential has full rank. In particular this is an isogeny factor of the Jacobian. Each choice \(a=6i^2\) implements the same elliptic target by rational square scaling.

**Branch and genus checks.** On the \(t\)-line each quartic \(t^4-36i^4\) has four simple roots. These root sets are pairwise disjoint. A common root with \(D\) would have \(s=t^2=\pm6i^2\); the three tests there are \(s^2+1=0\) and \((s\pm3)^2=8\), all impossible in Q. The roots of \(D\) are simple by its displayed factors. All degrees are even and all leading coefficients are one, so infinity splits. A simple root unique to each radicand proves independence of the squareclasses even over the algebraic closure of the constant field. Consequently \(X_m\) is geometrically connected. The cover of the \(t\)-line has degree \(2^{m+1}\), with \(12+4m\) geometric branch values each of inertia two. Riemann–Hurwitz gives
\[
                  g(X_m)=1+2^{m+1}(m+2).
\]

For \(m\ge1\) this common pullback is **geometrically nonhyperelliptic**. Each single-coordinate sign involution fixes every point above the private roots of its radicand, so each fixes at least \(4\cdot2^m\ge8\) points. On a hyperelliptic curve of genus at least two, its degree-two map to the projective line is unique up to automorphisms of the target. Any involution other than its covering involution descends to a nonidentity Möbius involution, with just two fixed points downstairs and hence at most four fixed points upstairs. Having two distinct involutions with more than four fixed points contradicts hyperellipticity.

**The resulting rank statement.** Choose the old maps from sections of the original twist so that changing \(w_0\) to \(-w_0\) negates them. The simultaneous sign change \(\delta\) of all \(w_0,\ldots,w_m\) negates all \(m+3\) maps. Its fixed field is
\[
 K_m=\mathbb Q(t,w_0w_1,\ldots,w_0w_m).
\]
Indeed adjoining \(w_0\) to this displayed field recovers every coordinate, giving precisely the quadratic extension. For \(m\ge1\) the involution \(\delta\) fixes no geometric point, since the only nonidentity inertia elements are single-coordinate signs. Hence \(g(K_m)=1+2^m(m+2)\). The curve \(y^2=x^3-36D(t)^2x\) has rank **at least \(m+3\)** over this explicit field. In addition to the inherited sections, its new sections are
\[
 x'=D(t)t^2/i^2,\qquad y'=D(t)(w_0w_i)t/i^3 .
\]
Transforming back to \(E_6\) over \(X_m\) gives the independent maps above. At the first step the Jacobian of the genus-13 source has four compatible elliptic copies, and the field of definition for the four twist sections has genus seven. This establishes growth with a varying base. The construction with a rational parameter and this same prescribed seed requires another argument.

The harmonic branch configuration supplies a control. For any nonzero rational \(a\), the source \(Y_a:w^2=t^4-a^2\) maps to \(E_a:y^2=x^3-a^2x\) by \((t^2,tw)\). It is a genus-one curve with a rational point at infinity, so this map up to translation is an isogeny. The branch pairs \(\{-1,1\}\) and \(\{-6,6\}\) on the \(s\)-line have the identical local degree pattern. The two elliptic targets have traces \(+6\) and \(-6\) at good prime 13, respectively. Thus \(Y_1\) has zero multiplicity of \(E_6\) over Q, while \(Y_6\) has one. Even moving the two branch values by a rational dilation can change the answer. Multiplication by a rational square preserves the explicit rational identification used in \(f_i\).

## A geometric realization of the full two-color pairing model

**PROVED over C.** Suppose a connected nonempty socket board has \(V\) vertices of odd degrees and \(S=2E\) individual sockets, matched into \(E\) colored edges. Loops and parallel edges are allowed. Choose a cyclic order on the sockets at each vertex. On the full socket set let \(\rho\) be the product of these vertex cycles, and let \(b,k\) be the products of the blue and black edge transpositions. They act on disjoint supports. The branch permutations
\[
                   \rho,\quad b,\quad k,\quad (\rho b k)^{-1}
\]
have product one. They generate a transitive action because one can move around any vertex and across every matched pair. The Riemann existence theorem gives a connected holomorphic degree-\(S\) cover of the projective line with these four marked values. Identity permutations are allowed at regular marked values. Replacing \(b,k\) by \(\alpha=bk\) gives the clean dessin obtained by inserting a bivalent white vertex in each original edge. The cyclic orders prescribe its oriented embedding. Both covers have genus
\[
           g=1+(E-V-F)/2,\qquad F=\#\mathrm{cycles}(\rho\alpha).
\]
This follows by counting ramification, or by the Euler formula for the embedded graph. Disjoint supports imply \(\mathrm{ind}(b)+\mathrm{ind}(k)=\mathrm{ind}(bk)\), where the index of a permutation is its degree minus its number of cycles. Splitting or merging the two branch permutations thus preserves genus. A Hurwitz interchange of the two adjacent color permutations just swaps them; its square fixes the labeled tuple. Their actual positions and the resulting complex structure need further data. [Gareth Jones, dessins and permutations](https://www.mat.univie.ac.at/~slc/wpapers/s35jones.pdf) · [Jones, maps and monodromy](https://arxiv.org/abs/1805.09764)

Pull back along the quadratic cover branched at the two **color** values and normalize. Above a branch value with local degree \(e\), a quadratic base change branches upstairs exactly when \(e\) is odd. This is the normalization of the local equation \(z^2=u^e\) up to a holomorphic unit. The number of odd cycles at the blue value is \(S-2E_b\); at the black value it is \(S-2E_k\). Their sum is \(S>0\), so the new cover of the old source is connected and ramifies at exactly \(2E\) points. Its genus is \(2g-1+E\). Its Prym, the identity component of the kernel of the norm between Jacobians, has dimension \(g-1+E\). This is space available for new quotients. The trace-13 example shows why its dimension alone does not determine their isogeny classes.

Changing the selected branch pair to the **vertex** and **face** values gives \(V+F_{\rm odd}\) ramification points, where \(F_{\rm odd}\) counts odd-length face cycles. The genus then becomes \(2g-1+(V+F_{\rm odd})/2\). On the same two vertices joined by three parallel edges, each of degree three, reversing the cyclic order at one vertex changes the face lengths from \(2,2,2\) to \(6\). The two original genera are 0 and 1. The respective color-pair pullbacks have genera 2 and 4, and the vertex–face pullbacks have genera 0 and 2. Every vertex degree, edge match and edge color can be held fixed.

### Two rotations on the actual tournament metagraph

**FINITE-EXACT.** Use the unfolded tournament classes, with a socket for each distinct presentation on the reference Hamilton path. A presentation is an integer whose bits, from least significant upward, record backward arcs on lexicographically ordered nonconsecutive pairs. Complement pairs the sockets, and axis-fixed presentations give the blue edges. Compare two choices of cyclic order at every vertex. One sorts by the integer word. The other sorts by the position of that word in the binary-reflected Gray list. Both cyclic orders keep all incidences and colors. The enumerated surfaces are connected in every displayed row. [Prior presentation and reflection decoder](../seven_vertex_tiling_gaps_paley_flags_20261130/replay.py)

| Tournament order | Classes | Sockets | Blue edges | Numerical faces | Numerical genus | Gray faces | Gray genus |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 2 | 1 | 1 | 0 | 1 | 0 |
| 4 | 4 | 8 | 2 | 2 | 0 | 2 | 0 |
| 5 | 12 | 64 | 8 | 4 | 9 | 2 | 10 |
| 6 | 56 | 1024 | 32 | 18 | 220 | 10 | 224 |
| 7 | 456 | 32768 | 256 | 144 | 7893 | 62 | 7934 |

Already at tournament order five the two color-branch pullbacks have genera 49 and 51. The change is entirely attributable to the choice of cyclic order at each class. A vertex list with the correct total capacity, or even the entire two-colored abstract metagraph, cannot determine this surface.

## What transfers from the two Hopf problems

**CITED / CONDITIONAL in their stated scopes.** The earlier curvature work treats positive sectional curvature on \(S^2\times S^2\), including the local perturbation question. Brendle and Hung report the positive metric in their revised preprint; the repository's quantitative two-scale perturbation estimate is conditional on its specified local curvature certificate. The separate complex-structure problem concerns \(S^6\). The repository audited the monodromy and integral boundary data of a proposed torus-family filling while leaving the analytic completion under audit. The matching construction above uses the classical existence theorem for covers of **curves**, which supplies exactly the missing geometric step in that dimension. Higher-dimensional torus-family fillings require additional analytic and gluing arguments. [Brendle–Hung, revised preprint](https://arxiv.org/abs/2608.19068) · [Local two-scale estimate](../local_hopf_power_wedge_20261128/README.md) · [Proposed torus-family filling](https://alpo.ge/s6.pdf) · [Repository S6 source and audit ledger](../../reference/CORE-PAPERS-HOPF-S6-2026-08-24.md)

**FINITE-EXACT on the displayed S6 local system.** The source's punctured base has two monodromy generators \(A_1,A_2\) of orders three and four acting on the rank-four dual lattice \(L\). The cusp monodromy is \(M_0=(A_1A_2)^{-1}=I+N\), where \(N^2=0\) and the Smith factors of \(N\) are \((1,1,0,0)\). Choose two of the three marked base values as the branch points of a double cover. On the thrice-punctured base this restricts monodromy to the kernel of the parity character with value one on those two loops. When the cusp branches its local monodromy is \(M_0^2=I+2N\), giving local coinvariants \(\mathbb Z^2\oplus(\mathbb Z/2)^2\). The same local Smith factors occur on the third exterior power. Whether torsion survives its other monodromies depends on the second branch point. [Source matrices and independent original Smith audit](../../../04-computation/hopf_s6_triangle_monodromy_snf_audit_20260824.py)

| Quadratic branch pair | Coinvariants of \(L\) | Of \(\bigwedge^2 L\) | Of \(\bigwedge^3 L\) |
|---|---|---|---|
| Order three, order four | \(\mathbb Z\) | \(\mathbb Z\) | \(\mathbb Z\) |
| Order three, cusp | \(\mathbb Z\) | \(\mathbb Z\) | \(\mathbb Z\) |
| Order four, cusp | \(\mathbb Z\) | \(\mathbb Z\) | \(\mathbb Z\oplus\mathbb Z/2\) |

If the order-three value branches, the cube of its loop is in the kernel of the linear representation and has odd parity. Multiplying any odd word by that cube gives an even word with the same matrix. Hence the monodromy image itself is unchanged. In the remaining case the order-four loop alone is odd among the two free generators. Schreier generators for the image are \(A_1,A_2A_1A_2^{-1},A_2^2\). For each exterior power, concatenate the columns of all three matrices minus the identity and take their Smith form. In the lexicographic basis \((123,124,134,234)\) of \(\bigwedge^3 L\), the column Hermite bases for the unrestricted and restricted relation lattices are \((e_2,e_3,e_4)\) and \((e_2,e_3,2e_4)\). Thus the lost relation is exactly the primitive fourth basis vector. This calculation is about coinvariants of a local system on the punctured base; computing homology after the proposed fillings also requires the boundary maps. Run `python3 hopf_monodromy.py` with SymPy.

There is also a direct application of the finite-graph Poisson criterion recovered from the curvature work. In the oriented embedding above set
\[
 \kappa(v)=1-d_v/2+\sum_{\text{corners at }v}\frac{1}{\deg(\text{face at corner})}.
\]
Summation gives \(\sum_v\kappa(v)=V-E+F=2-2g\). The image over the reals of the connected graph Laplacian consists exactly of the zero-sum functions. A vertex potential can therefore change \(\kappa\) by a Laplacian to a strictly positive function exactly when \(g=0\); the constant repaired value is \((2-2g)/V\). For a disconnected board the test applies to each connected component. This is a statement about a combinatorial vertex function. A sectional curvature bound for a four-manifold asks about every tangent two-plane. The same degree-three graph just exhibited admits or obstructs the discrete positive repair depending on its cyclic orders. [THM-3990, componentwise harmonic repair quotient](../../../01-canon/theorems/THM-3990-componentwise-harmonic-obstruction-and-repair-quotient.md)

The earlier Hopf/S6 audit also retained divisor gluing and finite-order versus unipotent monodromy; in particular it corrected an interpretation of an integer presentation kernel as analytic moduli. The port-transport work retained all holonomies at one common root to decide whether compatible choices glue. Here the corresponding measurable inputs are the full product-one tuple, the vertex cyclic orders, and for arithmetic elliptic quotients the field of definition and compatible maps. A tournament board supplies a special socket partition through Hamilton-path rerooting and a special partner pairing through complement. A cyclic order at its class vertices is an additional choice unless a construction supplies one canonically. [THM-3955, conductor torsion](../../../01-canon/theorems/THM-3955-node-cotangent-normalization-kernel-and-conductor-torsion.md) · [MISTAKE-480, gauge correction](../../../01-canon/MISTAKES.md#mistake-480-2026-08-24-hopfs6-clutch-synthesis----a-kernel-of-raw-twist-coordinates-was-mistaken-for-lost-analytic-moduli) · [Simultaneous port compatibility](../hopf_sierpinski_port_recovery_20261023/REPORT.md)

Run `python3 hopf_covers.py` here to check the elliptic identities, traces, four genus computations and color sums independently on small connected rotation systems.
