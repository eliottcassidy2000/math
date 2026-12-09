# Quarter traces, three-report normalization, and the missing diagonal

**9 December 2026.** This extends the concurrent [quarter-trace and tiling edge dictionary](quarter_traces_94_tiling_edge_seams_20261209.md) rather than duplicating its order-five census. Main new result: the two branches at \(-29/16\) have the exact 2-adic normalization chain of indices \(256\to4\to1\) when we retain one, two, and three successive named reports. The cross-branch comparison at the first stage has Smith quotient \((\mathbb Z/8)^2\). For the matrix side, a three-factor trace gives an exact probe for each discarded diagonal bit. Neither construction is a global absolute shtuka.

## 1. Where 9/4 actually enters

The [quadratic trace/reversal chart](arithmetic_braids_20260917_geometry.md) gives
\[
 c=-7/4-(\sigma+1/2)^2,\qquad
 \sigma=-3/4,-1/4.
\]
The centered coordinates are \(-1/4,+1/4\). On the two-state trace matrix \(X=\operatorname{diag}(-3/4,-1/4)\), put \(U=X+I/2\). Then \(U^2=I/16\)! The signed first readout distinguishes the branches; \(U^2\) cannot. The affine map \(X\mapsto(3/2)X+I/4\) multiplies \(U\) by \(3/2\), hence the squared readout by \(9/4\). The unhalved shifted tripling \(X\mapsto3X+I\) has the same fixed center and scales the second readout by 9 instead. This is a literal shared affine linearization with the \(a=2\) form of shifted tripling in the [9/4 matrix multiplication preprint](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex). The complexity exponent there additionally uses concavity and rank, as detailed in [THM-4568](../../01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md); a squared coordinate does not transfer that proof.

There is a second exact \(9/4\): the split cycle \(-7/4\to5/4\to-1/4\to-7/4\) has spacing \(3/2\) when sorted. This is a spatial gap squared, not a return derivative. The question for integral transport is what survives after the two trace branches are identified by their equal quadratic readout.

## 2. Two cubics, one seam, and two independent depths

Use the integral coordinate \(z=2x+1/2\) on the six-cycle-point scheme (two distinct period-three cycles). Its two monic cubics and its transport are
\[
 P_0(z)=z^3-9z,\qquad P_1(z)=z^3-z^2-10z+8,\qquad
 F(z)=\frac{z^2-z-6}{2}.
\]
Thus the \(-3/4\) trace branch has roots \(-3,0,3\); the \(-1/4\) branch has root sum 1 in this chart. The factor \(9\) in \(P_0\) is the squared split-cycle gap in the \(z\) coordinate, four times \(9/4\) in \(x\). Direct substitution modulo each cubic proves \(P_i(F(z))=0\) and \(z+F(z)+F^2(z)=i\). On each set \(F\) is a 3-cycle (the split branch by inspection; the irreducible branch by Galois equivariance and a fixed-point polynomial of degree two).

Put \(B=\mathbb Z_2[z]/(P_0P_1)\), \(B_i=\mathbb Z_2[z]/P_i\). Ordinary two-factor CRT gives an injection \(B\hookrightarrow B_0\oplus B_1\), with cokernel \(\mathbb Z_2[z]/(P_0,P_1)\). This is the named gluing quotient; the two branch images must agree there. Evaluating \(P_1\) at \(-3,0,3\) gives \(2,8,-4\), and the resultant is \(-64\). The exact quotient is stronger: multiplication by \(P_1\bmod P_0\) in basis \(1,z,z^2\) has matrix
\[
 \begin{pmatrix}8&0&0\\-1&-1&-9\\-1&-1&-1\end{pmatrix}.
\]
The single-entry gcd, two-minor gcd and determinant absolute value are \(1,8,64\). Hence the seam as an additive group is \((\mathbb Z/8)^2\), not one depth-six coordinate.

The arithmetic that coexists with this seam is different at 2 and 31. \(P_1\) is irreducible by the rational-root test, and its discriminant is \(62^2\), so the field is cyclic cubic. At 2 the unique simple odd residue root lifts by Hensel; since the extension is cyclic cubic this implies all three roots are in \(\mathbb Q_2\). At 31, \(P_1(z+21)\) is Eisenstein. It is totally tamely ramified there, so the field discriminant is \(31^2\) (the conductor at 31 in the discriminant sense consists of its two nontrivial characters). One can also see the index-two integral basis explicitly: \(1,z,F(z)\) is integral, with discriminant \(62^2/4\); at 31 the Eisenstein uniformizer generates the maximal order. Thus the one-report branch is a nonmaximal glued order at 2 even though its field is unramified there. Distinguish this **order conductor** from a genuinely ramified field place, as in the [golden bad-place tests](absolute_pisano_ramified_phase_20261209/README.md).

## 3. The exact repair is a marked third report, or a branch tag where needed

The normalization at 2 is \(A=\mathbb Z_2^6\). The old one-report order has index \(2^8=256\) in it: \(P_0\) and \(P_1\) each have a discriminant with 2-adic valuation 2, and the cross resultant contributes twice 6 to the product discriminant. Equivalently the two individual index-two orders and the cross index 64 multiply to 256.

The simple odd root on the second branch is \(207\bmod256\); following \(F\) gives the residue cycle \(15,6,12\bmod16\). Computing ahead with enough extra 2-adic precision matters because \(F\) divides by 2. On the other branch \(-3,3,0\) are the actual cycle. The three parity reports are therefore precisely the six nonconstant binary words of length three, with weights 2 on trace \(-3/4\) and 1 on trace \(-1/4\). They separate all six sites. The reductions of the three functions generate all functions on these six distinct binary addresses (use products of coordinate indicators and their complements). By Nakayama the resulting integral algebra is \(A\).

For two reports, the parity classes \(00,11\) are singletons and \(01,10\) are two-point fibers. In each two-point fiber the difference ideal of the reported coordinates is exactly \(2\mathbb Z_2\): the two points agree mod 2, and the second coordinate differs by exactly one power of 2 (mod 16 the comparisons are \(-3\) vs \(15\), and \(0\) vs \(6\)). To see this gives the entire order, split it into its four residue classes by lifting the idempotents of its reduced finite algebra over the complete base. On each two-point class, a diagonal copy of \(\mathbb Z_2\) and one coordinate with difference \(2\) times a unit generate every allowed pair with equal parity. Consequently the two-report quotient is exactly \((\mathbb Z/2)^2\), of index 4. A branch tag, \(z+F(z)+F^2(z)\), supplies the missing distinction in the two ambiguous fibers; it need not be recorded on the singleton fibers. Globally this does not eliminate all bad-prime issues: at 3 the split branch still has the old lattice of index \(3^3\), and \(F\) has unit denominator there so adding reports does not change that lattice.

Each local branch at 2 gives a trivial three-sheet local Galois action, and each dynamical return gives the same three-cycle permutation trace sequence. Neither trace alone sees the seam. The lifted map is allowed on the three-report normalization: it simply permutes six sites. It cannot preserve the two-report order, since its square as needed loses which of the two points in a fiber it came from (already shifting the \(01\) prefixes to \(10\) vs \(11\) distinguishes them). This is a concrete coefficient-level analogue of a comparison that is coherent only after keeping the state it actually acts on.

## 4. Exactly what each metagraph edge represents

With tournament order \(N\), set \(m=N-1\), and \(k=\binom m2\). A full binary \(m\times m\) square comprises two marked Hamilton-spine tilings of order \(N\) and \(m\) seam bits. Ignoring the reflexive diagonal gives \(2^{2k}\) **ordered** witnesses: an edge between two marked tilings (possibly the same) in the complete reflexive witness graph. Each witness represents \(2^m\) full boards, not just one. At \(N=5\) this gives \(4096\) witnesses from \(64\) marked tiles and \(65,536\) full boards. There are \(2080\) unordered witnesses under transpose. After merging to the ten metagraph classes, the concurrent census finds \(592\) ordered witness-loops but only \(64\) literal equal-tile loops. The local arc-flip graph is the Hamming-one restriction, not this complete witness graph. See [THM-5041](../../01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md) and the [new concurrent edge count](quarter_traces_94_tiling_edge_seams_20261209.md#2-every-square-gives-an-ordered-edge-witness-not-necessarily-a-local-move).

The graph of ordered endpoints is still a groupoid under matching endpoints. That associative law is **not** ordinary matrix multiplication. Two sharpenings explain exactly why.

* There is no nonzero associative algebra quotient of the full matrix algebra over a field that kills its diagonal matrix units but keeps its off-diagonal units. Killing any \(E_{ii}\) in a two-sided quotient kills \(E_{ji}E_{ii}E_{ik}=E_{jk}\) for every \(j,k\). So changing the rebracketing or setting the seam to a different constant cannot repair the universal quotient.
* A forgotten diagonal bit has a **closed trace witness** involving only two fixed off-diagonal probes:
\[
 \operatorname{tr}(E_{ji} B E_{ij})=B_{ii},\qquad j\ne i.
\]
For \(m\ge2\) arbitrary future closed products therefore require all \(m\) seam bits per factor, even if a single projected trace pairing or a prescribed partner needs fewer. More generally for off-diagonal \(A,B,C\) and diagonal \(D,E,H\), the trace of \((A+D)(B+E)(C+H)\) differs from \(\operatorname{tr}(ABC)\) by \(\sum_i[d_i(BC)_{ii}+e_i(CA)_{ii}+h_i(AB)_{ii}+d_i e_i h_i]\). These are exactly the closed walks whose intermediate same-label step was not visible in the diagonal-free board. A same-label step across two named copies can be carried as a marked transition instead of a reflexive loop on one copy.

On the absolute side, the two constructions give one operational lesson with two different proofs: drop a seam after the trace or product that consumes it, not before. For the quadratic branches there is a smallest conditional tag that repairs a specific transport; for universal matrix products the entire seam is detectable. An absolute theory must decide which comparisons it actually composes before deciding what can be forgotten. This complements [Scholze's proposed base and flow](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) but does not realize these coefficient charts geometrically on that base.

[Exact replay](quarter_trace_three_report_replay.cjs).
