# Tournament Gram tomography: the binary square, collisions, and one weighted recovery

2026-12-09. Extends the [paired binary tilings](../paired_tilings_multiplication_wedge_20261209/README.md), the [primitive-frequency tournament and Moore data](../primitive_tournament_moore_holonomy_20261208/README.md), and the [integer GRH Gram criterion](../grh_real_integer_pick_matrices_20261209/README.md). Here the Gram factorization is explicitly known; for GRH finding a positive realization from the arithmetic entries independently of the zero statement is the missing step.

## 1. What the unweighted binary Gram actually knows

For the zero-diagonal adjacency A, A+A^T=J−I. The entries of G=AA^T count common out-neighbors, and its diagonal is the score vector d. Moreover
\[
   (AA^T-A^TA)_{ij}=(AJ-JA)_{ij}=d_i+d_j-(n-1).
\]
So switching from common out-neighbors to common in-neighbors does not provide a second independent measurement.

If U is a regular module (all vertices outside U contact every vertex in U uniformly), reversing its internal arcs leaves both ordinary Grams unchanged. Inside the module the internal matrix is normal by the displayed identity, and external contributions are unchanged; across the boundary the contribution inside U depends only on its uniform external contacts and its constant internal row and column sums. Independent reversals of disjoint regular modules likewise leave the ordinary views unchanged.

A literal nonisomorphic/nonconverse example uses the 11-vertex regular chiral tournament with row bit masks 124,229,248,370,930,1984,1936,1801,1543,1039,31. All internal scores are 5. The sorted lists of directed-triangle counts in the individual out- versus in-neighborhoods are (0,0,1,2,3,3,3,4,4,4,4) and (0,0,1,2,3,3,3,3,4,4,5), so the module is not self-converse. Add a universal source and reverse only the module. The two boards have the same labeled Grams, are nonisomorphic because the unique source pins the module, and are not converses because both have a source but no sink.

One marked cut S already detects every toggle in a specified family of disjoint regular modules if and only if it splits each of the modules. Measure A diag(1_S) A^T in addition to G. When a module R is reversed, the change in its partial row counts (the diagonal of this marked Gram) is, up to sign, (A_R−A_R^T)1_(S∩R). A skew tournament matrix has full rank in even order, because mod 2 it is J−I and invertible; in odd order its even principal minors give corank one. On a regular module its kernel is precisely the constants. Thus any split detects its reversal, on its own vertices without interference from other reversed modules. When the cut misses or contains the whole module, the weighted Gram is unchanged for the same reason as the ordinary one. The result concerns distinctly labeled orientations; it does not assert that a detected reversal changes the Hamiltonian path count.

## 2. Exact recovery from one modestly weighted *binary* Gram

Let D=diag(1,…,n), C=1+n(n+1)/2, and form
\[
       F=A(CI+D)A^T .
\]
This one integer matrix determines the entire **labeled** tournament, not just up to converse. The largest column weight is O(n²). Indeed F=CG+W with W=ADA^T and 0≤W_ij<C, so quotient and remainder recover both G and W.

Now append an all-ones row to A algebraically, obtaining B=[A;1^T]. No extra measurement is required:
\[
 BB^T=\begin{pmatrix}G&\mathrm{diag}(G)\\ \mathrm{diag}(G)^T&n\end{pmatrix},
 \quad
 BDB^T=\begin{pmatrix}W&\mathrm{diag}(W)\\ \mathrm{diag}(W)^T&\sum j\end{pmatrix}.
\]
Here diag means the column vector of diagonal entries; these are the respective (weighted) row sums because A is binary. Geometrically the appended row is the output of a known universal source, without needing to include its identically zero column.

Crucially B has full column rank for any tournament, even when A is singular: if Ax=0 and 1^Tx=0 over the reals then
\[
 0=2x^TAx=x^T(J-I)x=-\|x\|^2.
\]
Write H=BB^T, Z=BDB^T and use the inverse of H on its image V. Then M=(Z H^{-1})|_V acts by M B=B D, with pairwise distinct known eigenvalues 1,…,n. Its projector onto the j-th eigenspace can be constructed exactly by the Lagrange polynomial in M, extended to act by zero on V^⊥. Multiplying this projector by H gives b_j b_j^T, where b_j is the j-th column of B. The last coordinate of b_j is 1, so the last column of this rank-one factor is b_j itself. This recovers A exactly. Equivalently choose any invertible square submatrix of B by selecting n rows, so the calculation can be carried out with rational matrices and no numerical spectral tolerances.

Companion signed version: for even order the skew comparison S=A−A^T is invertible (the same mod-2 argument; see [On unimodular tournaments](https://arxiv.org/abs/2109.11809) for surrounding determinant results). Its unweighted and distinctly weighted Grams identify each sign column up to sign, then skew symmetry makes all column signs agree relative to the original. This leaves exactly converse; one known arc resolves it. The binary proof above is stronger for tomography because the anchor fixes the signs automatically and works in odd order too.

## 3. How this attaches to arbitrary binary squares

Two distinct lossless views are useful. The earlier two-tiling chart takes a binary n×n board as two fixed-spine tournament presentations on n+1 vertices plus n seam bits; the strict triangles are independent. For a single physical tournament, take two fixed n-vertex internal tournaments, with the given n×n binary board as its cross block and J−B^T as the reverse block. Then the weighted Gram theorem on 2n vertices recovers every entry of the original board. Here the square is a cross-contact rectangle, not claimed to be the same construction as the two tilings.

An arbitrary binary square decomposes instead as (B+B^T,B−B^T). Its undirected symmetric part includes joint zeros, mutual ones, and the diagonal; the skew part remembers orientation differences. On a tournament the symmetric part is known in advance (J−I), and this is exactly the extra identity that makes the all-ones anchor sufficient. Gram data without marked perspective labels can still forget orientation, as the 12-vertex collision shows. With the labels, matrix-wide spectral compatibility recovers what the pair counts alone suppress.

The exact replay verifies the modular image-space projectors and integer quotient/remainder packing, along with the explicit collision. The claims are algebraic and do not rely on those checks.
