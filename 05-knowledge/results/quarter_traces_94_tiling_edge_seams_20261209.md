# The two quarter traces and the diagonal-free two-tiling edge space

December 9, 2026. Inherits the [quadratic trace/reversal chart](arithmetic_braids_20260917_geometry.md), the [exact 9/4 growth reader](../../01-canon/theorems/THM-4568-the-nine-fourths-growth-lemma-is-exactly-sharp.md), the [paired tiling square](paired_tilings_multiplication_wedge_20261209/README.md), the [actual merged metagraph](aliquot_20_metagraph_10_radix9_64_first_return_20261209.md), and the [five-site Frobenius multiplication](growing_abc_prime_repair_20261203/MATRIX.md).

## 1. The quarter traces are equal-energy states about the shifted-tripling fixed point

For the centered monic quadratic with a marked period-three cycle of trace σ, the prior trace formula is

    c(σ) = −7/4 − (σ+1/2)².

The companion branches −3/4 and −1/4 are σ=−1/2±1/4, not negatives of one another in the uncentered chart. Their common −29/16 parameter is determined by the norm-like quantity E=−7/4−c=(σ+1/2)²; the sign of σ+1/2 tells the two factors apart. The shifted-tripling map h↦3h+1 used at a=2 in the [matrix-multiplication preprint](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex) is exactly dilation by 3 in this centered coordinate. Applying it to the two traces gives −5/4 and 1/4, the pair for c=−37/16. Moreover time reversal on the chosen cycle is σ↦−σ−3/2. This sends −1/4 to −5/4, and fixes −3/4. The target pair is obtained without assuming that dilation itself preserves a rational cycle. Indeed the original −3/4 cycle splits over Q, while the opposite period-three factor at c=−29/16 need not split: its numerator polynomial is y³+y²−41y+23 (substitute x=y/4 in the known cycle cubic), which has no rational root by the rational root test. Time reversal preserves the field for the marked −1/4 branch, not the split branch which it fixes.

There are two distinct exact readings of 9/4:

* For the real affine odd Collatz branch x↦(3x+1)/2, put x=2σ. Then σ↦3σ/2+1/4 and σ+1/2 scales by 3/2. Consequently E scales by 9/4 and c goes from −29/16 to −121/64. This transports the trace **parameter**, not the three-cycle itself, and does not assert that the half-integral x inputs are positive odd integers.
* The rational cycle −7/4→5/4→−1/4→−7/4 is an arithmetic progression of spacing 3/2, so its squared separation is also literally 9/4. The spacing is forced: write the ordered sites a,a+h,a+2h with the above cyclic pattern. Subtracting successive evaluations gives 2a+h=−2 and 2a+3h=1. Thus h=3/2. The step is not the return derivative, which is 35/8.

The paper's upper bound uses shifted tripling plus separate concavity and a rank cap. At the critical point 3·(3/4)=9/4. The shared affine centering is exact; the cycle identities alone are not a tensor rank argument and the two obstructions have different hypotheses.

## 2. Every square gives an ordered edge witness, not necessarily a local move

Use N for tournament order and m=N−1 for the square side. A board B has m² binary entries. For i<j among 1,…,m, use B_ij for chord (i−1,j) on a fixed Hamilton spine 0→1→…→m, and B_ji for the same chord on a second tiling. Bits B_ii are seam labels, not tournament self-arcs and not spine directions. Let k=binom(m,2), and q=2^k. Then:

    full board                = ordered (upper tiling, lower tiling, seam)
    diagonal-ignored board    = ordered (upper tiling, lower tiling)
    unordered witness         = orbit under transpose.

So there are q²=2^(m(m−1)) witnesses after diagonal erasure, not 2^(m²). Each represents 2^m full boards. The hypothetical graph is a complete graph with loops on q marked tiles: an equal pair is a loop, an unequal pair is an edge whose two directions are transposes. The unordered lossless count is q(q+1)/2, including the q literal loops. The actual single-chord move graph is only the k-cube: the address difference of the two triangles must have Hamming weight one. All Hamming weights d occur in layers of q·binom(k,d) ordered witnesses. Complement and mirror are yet other address rules, not arbitrary board edges.

At matched fixed normalization one can keep the seam ignored, set it to zero, or set it to one, but these are different matrix operations. If the chosen operation is transpose/composition on marked endpoints, no seam is needed: (u,v) followed by (v,w) gives (u,w). This is the pair groupoid, **not** ordinary matrix multiplication of the boards.

After merging marked tilings by isomorphism and converse, let s_i be the number of presentations over node i. A directed class witness has multiplicity s_i s_j, including s_i² for loops. Under transpose, an undirected nonloop has s_i s_j witnesses, and a loop has s_i(s_i+1)/2. In particular two unequal marked tiles can give a genuine quotient loop; these are precisely the off-diagonal terms inside a class fiber. The quotient's all-witness adjacency matrix is s sᵗ, rank one; all nontrivial geometry lives in the retained witness data or in restrictions such as the local-flip layers.

At N=5, exact finite census gives fiber sizes 1,1,2,3,5,9,9,10,11,13. There are 4096 ordered diagonal-free boards, 592 of them quotient loops; 64 of the 592 are literal loops. Transpose leaves 2080 unordered witnesses, including 328 quotient loops, on just 55 unordered node pairs including loops. Every count becomes 16 times as large if one restores the seam in the appropriate directed count. For the ordered full square there are 65536 boards. The archive's 64 tilings to 10 nodes is the vertex projection, not the edge count.

## 3. What ordinary multiplication can still see after erasure

Over F_2 or any commutative ring, write boards as A+D and B+E with A,B zero diagonal and D,E diagonal. With off denoting projection off the diagonal,

    off((A+D)(B+E))_ij = (AB)_ij + d_i B_ij + A_ij e_j       (i≠j)
    tr((A+D)(B+E)) = sum_(i≠j) A_ij B_ji + sum_i d_i e_i.

Thus the hidden seam does not contaminate the polarized cross-half trace pairing if we take zero-diagonal representatives (or subtract the seam pairing). The surviving form is nondegenerate: A_ij is probed by E_ji. It is the trace pairing between opposite tiling halves of *different* boards, not the trivial trace of an individual board after its seam is deleted. Over integers A=B gives twice the count of reciprocal off-diagonal ones; in characteristic two the form is alternating. If the reference seam is all ones, the known seam trace correction is m.

For arbitrary ordinary products, constant zero seams on inputs do not give a closed multiplication law on the projected outputs. Resetting the seam to zero after each product is nonassociative for m≥3: use (A,B,C)=(E12,E21,E13). The left association vanishes; the right returns E13. The transient diagonal E11 is precisely the memory lost by the left route. This is a tiny explicit associativity failure underneath the metagraph's apparent pair composition.

But for one product full diagonal memory is often unnecessary. Over F_2 and for fixed marked A,B, form a bipartite graph on the m d-row variables and m e-column variables. For i≠j:
* if A_ij=B_ij=1, link d_i to e_j (the output sees their sum);
* if only B_ij=1, pin d_i; if only A_ij=1, pin e_j;
* if neither, mark nothing.

The kernel of the seam-to-output map consists exactly of vectors constant on each connected component, with the constant forced to zero on any pinned component. So the minimal number of seam bits for this product is 2m minus the number of unpinned components, counting isolated vertices. It is attained by recording a basis of independent output parities. For both off-diagonal matrices all ones and m≥3 this is 2m−1: one simultaneous flip of all row and column seam bits remains invisible. With disjoint full-support cyclic matchings selecting one pin at each variable, all 2m seam bits are necessary. Across arbitrary partner matrices, every individual seam bit of a factor is detectable via a single off-diagonal matrix unit. Keep the product-specific quotient if there is one known partner, the whole seam if arbitrary future multiplication is allowed.

This gives a three-level dictionary: a class edge names the possible pair, the two marked tiles specify the off-diagonal form and its trace probes, and a minimal seam channel supplies precisely the further information the requested product needs. For iterated products the product diagonal must itself be transported rather than reset.
