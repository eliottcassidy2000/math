# Radix four on six tournament edges, radix five on the golden overlap

**PROVED:** two exact towers with composition receipts. The edge tower gives the full denominator spectrum of the tensor Hodge projection and a sharp storage distinction from Boolean diagonal bits. The arithmetic tower refines the actual four-phase golden comparison into a graded radix-five model with all optimal elementary divisors forced; incompatible cuts accumulate an exact ideal. This is a construction/test for an absolute comparison object, not a descent to an absolute base.

Inputs: [the structural phase-cut theorem](structural_laws_for_ramified_transport_20261209/README.md), [the actual polarized golden quintic](golden_quintic_polarized_pentagon_20261209/README.md), [elliptic overlap before endpoints](absolute_gluing_first_dyadic_overlap_20261209.md), [paired tilings](absolute_quarter_traces_tiling_edge_composition_20261209.md), [opposite-edge clutch](../../01-canon/theorems/THM-2756-opposite-edge-projectors-parity-cancellation-and-integral-clutch.md), [the marked tournament cube](tournament_cube_scissors_20261209/README.md), and [AMM 12592's doubling mechanism](amm12592-doubling-structure-boxeph.md) and [floor-profile slack](amm12592-Elin-theorem-boxeph.md). These last two distinguish a deterministic one-level witness construction from the stronger claim that its full boundary record closes under iteration. Here the boundary records are computed at arbitrary depth.

## 1. Four vertices force a denominator of four on six edges

Use the six marked comparisons of a four-vertex tournament as an orthonormal edge-coordinate lattice \(E=\mathbb Z^6\); changing an arc is a sign change of the corresponding cochain. Fix the reference orientation once, and let \(B\) be its vertex-edge incidence map (the column of a directed reference edge \(i\to j\) is \(e_i-e_j\)). Its image is the rank-three lattice of sum-zero vertex vectors. Since
\[
 BB^\top=4\,1-J_4,\qquad P=\frac14 B^\top B ,
\]
\(P\) is the orthogonal projection to the cut component. For an edge array \(x\) with vertex imbalance \(d=Bx\), its cut on \(ij\) is \((d_i-d_j)/4\), and the leftover is a circulation. This normalizes the **six edge coordinates using four vertices**, without choosing six independent vertex amplitudes. An edge sign may be given by a tournament, but the lattice of later linear combinations has arbitrary integral coefficients. On a fixed sign net a switch of vertex signs means toggling the cut edges, not flipping independently chosen edge entries.

Set \(Q=4P\). Delete the last row of \(B\) to obtain the onto map \(B_0:\mathbb Z^6\to\mathbb Z^3\). Restoring the last row as minus the sum gives \(Q=B_0^\top(1+J_3)B_0\). A unimodular change of the six generators makes \(B_0=(1_3\mid0)\). The nonzero Smith entries of \(Q\) are therefore \(1,1,4\): \(1+J_3\) has determinant 4, and its entries and a two-by-two minor have gcd 1.

The tensor tower consists of six-letter words of length \(k\), with normalized projection \(P^{\otimes k}=Q^{\otimes k}/4^k\). It is compatible with forming another marked comparison factor. Adjacent edges in each factor give a numerator \(\pm1\), so \(4^k\) is a sharp common denominator. Tensor the unimodular reductions above. On the \(3^k\) nonzero Smith channels, the numerator has valuation in radix four exactly
\[
 4^j\ \text{with multiplicity}\ \binom{k}{j}2^{k-j},\qquad 0\le j\le k .
\]
The entire fractional residue of the normalized projection, i.e. its image mod the integral output lattice, is consequently
\[
 \bigoplus_{j=0}^{k-1}\left(\mathbb Z/4^{\,k-j}\right)^{\binom{k}{j}2^{k-j}} .
\]
The depth update for the residual digits on a nonzero channel of order \(4^s\) is **one channel still at \(4^s\), two at \(4^{s+1}\)** (include the trivial order-one channel in the recursion). All residue possibilities are attained by integral edge arrays; the number of bits needed to recover every possible fractional residue is exactly \(4k3^{k-1}\). For instance \(k=1\) gives two radix-four coordinates and \(k=2\) gives four order-16 and four order-4 coordinates. Denominators grow by powers of four, but the channels on which they grow and the unglued directions are also specified.

For one quartet the residual group can also be written intrinsically as
\[
 \{z\in(\mathbb Z/4)^4:\sum z_i=0\}/\langle(1,1,1,1)\rangle.
\]
Indeed \(Px\) is integral precisely when all coordinates of \(Bx\) agree mod 4. Every mod-4 vector of sum zero has an integer lift of exact sum zero, and B is onto that lattice. This is the complete graph critical group in edge language, compare [Biggs](https://emis.de/ft/43304).

### Same capacity as hidden Boolean loops, different gluing

In a marked \(m\times m\) Boolean board, assume the off-diagonal is already known and future products with arbitrary Boolean matrices can be queried. Exactly **\(m\) further bits** are necessary and sufficient to predict all those products, even if the answer is observed only off diagonal. With \(u\ne v\), the marked experiment
\[
 E_{ui}\,A\,E_{iv}=A_{ii}E_{uv}
\]
isolates one unknown bit; every two distinct diagonal fillings can be distinguished by such an experiment. Storing the \(m\) diagonal bits is sufficient under Boolean, integer, or binary-field products (the displayed necessity works in all three). This is a behavioral gluing law, not a claim about predicting all continuations from an unmarked tournament or only from its Hamilton count.

At \(m=4\) the four bits occupy exactly two radix-four digits, equal in capacity to one cut-lattice seam. But there is **no relabeling-equivariant bijection** between the two 16-element sets. The Boolean diagonal has two globally fixed vectors, all zero and all one. In the displayed residual group, if a class is fixed by a transposition then the two swapped coordinates agree: their difference has two zero coordinates, so cannot be a nonzero constant vector. A class fixed by every relabeling therefore has all coordinates equal and is zero. A fixed marked frame lets one pack either record as two digits; it does not identify their transport. At higher depth the tensor edge residue has the multinomial spectrum above, not four Boolean bits per tensor factor. This is the exact distinction between the AMM-style carry question (can one propagate all future tests?) and matching raw capacities.

## 2. The five-spaced refinement, including the actual cokernel

The known golden comparison is \(A_1=(0,2)\to B_1=(1,1)\) in a four-phase ramified chart, with Smith exponents \(\{1,3\}\). To iterate its marked overlap rather than guess from determinants, choose compatible uniformizers \(t_k\) with
\[
 e_k=4\cdot5^{k-1},\quad t_k^{e_k}=5,\quad t_k=t_{k+1}^{5},\qquad D_k=\mathbb Z_5[t_k].
\]
These are DVRs (the displayed monic polynomial is Eisenstein). The exact model at higher depth is the **marked \(\mathbb Z/e_k\)-graded comparison**. Equivalently the finite diagonalizable group scheme \(\mu_{e_k}\) coacts by \(t_k\mapsto t_k\otimes u\), with \(u^{e_k}=1\); restriction to coefficients pulled from the preceding chart uses \(u^5\). This gives an honest extension of the marked grade rules, not a claim that the original quintic Galois actions acquire extra phases, or that a tame diagonalization theorem works for wild point actions. At depth one the grade rule agrees with the actual four-phase calculation. A degree-preserving matrix has entry from weight \(a\) to weight \(b\) in \(t_k^{[a-b]_{e_k}}\mathbb Z_5\), using the convention of the earlier theorem.

Refine the source and target by
\[
 A_{k+1}=5 A_k+\{0,2\},\qquad
 B_{k+1}=5 B_k+\{1,1\}.
\]
Thus the source ranges over digits \(0,2\) in base five, the target has every digit 1 with multiplicity \(2^k\). At each level all targets have the same weight, so every map factors by obligatory source column powers. After that factorization the residual matrix is over \(\mathbb Z_5\); an optimum is precisely one with invertible residual matrix. **Every locally optimal map therefore has the same whole list of elementary divisors.** If an old exponent is \(d=[a-b]_{e_k}\) then the two new ones are \(5d-1,5d+1\), with no extra wrap or underflow since \(1\le d\le e_k-1\). The outgoing and reverse directions have the same exponent multiset; reverse maps factor by rows.

It follows that the Smith list at depth \(k\) is the list obtained by iterating
\[
 \{1,3\}\longmapsto\{4,6,14,16\}\longmapsto\cdots
\]
using \(d\mapsto(5d-1,5d+1)\). The determinant valuation on \(D_k\) is \(e_k\,2^{k-1}\). In one chart record all three quantities separately:
\[
 \text{length }4\cdot10^{k-1},\qquad
 \text{determinant ideal }(5^{\,2^{k-1}}),\qquad
 \text{cokernel cardinality }5^{\,4\cdot10^{k-1}}.
\]
The normalized determinant valuation per source, with \(v(5)=1\), stays \(1/2\), rather than growing with the increased ramification denominator. The factor \(5^4\) at depth one was a cardinality, not the determinant ideal \((5^4)\). The recursion is derived from the required overlap and keeps the full Smith defects, not just their sum.

## 3. Compose the actual ideals, and keep one more mark when necessary

For profiles on a common \(e\)-clock, put \(F_i(r)=\#(A_i<r)-\#(A_{i+1}<r)\) and \(f_i(r)=\max F_i-F_i(r)\). The latter is nonnegative and vanishes at some cut. The endpoint seam for the composite of optimal maps has normalized record
\[
 f_{\mathrm{end}}=\sum_i f_i-h,\qquad h=\min_r\sum_i f_i(r).
\]
The extra determinant ideal carried by the composite is \((t^{eh})\), or \((5^h)\) in the towers above. This follows from the prefix formula with the weight sums telescoping. It also gives a direct algorithm for brackets: combine two nonnegative records by adding and subtracting their joint minimum, and add that minimum to the stored number of full wraps. Normalizing at any intermediate step subtracts a constant, which transfers exactly to the stored wraps, so **the profile plus wrap register is associative**. An endpoint-only profile forgets the wrap register. Its value \(h\) is zero exactly when a common optimal cut survives through the chain.

Even the wrap count is insufficient for the full module. In the depth-one round trip choose the ordered exponent lists \((3,1)\) from source to midpoint and \((1,3)\) on the return rows. Identify midpoint ports in the same order, giving \(t^4\,1_2\), with exponents \((4,4)\); or swap the midpoint ports, giving a monomial matrix with exponents \((2,6)\). That swap is legal because the midpoint weights coincide. Both composites have determinant ideal \((5^2)\), while the direct comparison has zero cost. Thus the optimum cut and accumulated ideal are enough for a determinant estimate, but an elementary-divisor or multiplicity estimate requires the **actual relative middle frame**. The same choice persists at arbitrary depth: pair each exponent with its own return complement for all-equal \(e_k\) defects, or permute midpoint ports between distinct exponents to obtain unequal defects with the same sum. This is the integral counterpart of the Boolean test that diagnoses a hidden loop only when its shared port is used.

## 4. A criterion for the next arithmetic construction

A proposed comparison can be iterated if it supplies (i) marked branch grades or a geometric replacement, (ii) the common optimal cut or the exact accumulated excess ideal, and (iii) the shared residue frame when individual minors are needed. These are independent checks: local tame phases do not impose the higher wild grading, and two visible graphs with the same path brackets need not have the same integral residues. The two radix towers provide exact hostiles and positive controls at all depths. The open geometric step is to identify an arithmetic overlap that supplies the finer marks without imposing them artificially, then bound the excess ideal and the norm of the same marked lift in that geometric frame.
