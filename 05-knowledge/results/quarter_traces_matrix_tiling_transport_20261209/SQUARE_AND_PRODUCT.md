# The square is a hypothetical edge between marked tilings

This extends the exact [THM-5041 matrix–tiling decomposition](../../../01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md). Let N be tournament order, m=N−1 the number of gaps in its specified Hamilton spine, b=binom(m,2), and let V be the cube of 2^b possible tilings.

## A counting dictionary, including the one-endpoint cases

An m-by-m binary square is exactly (d,U,L), with diagonal d in {0,1}^m and ordered endpoints U,L∈V; U_ij=A_ij and L_ij=A_ji at i<j. A pair of gap labels i<j indexes the free comparison (i,j+1) in either Hamilton-spine tiling. Thus:

* **Fixed reflexive diagonal:** exactly 2^(m(m−1)) matrices, each one an ordered hypothetical edge, including self-loops. If the diagonal was arbitrary and merely forgotten, the map has exactly 2^m matrices in every fiber.
* **No ordering of the endpoints:** quotient by transpose, giving 2^b loops and binom(2^b,2) nontrivial unordered edges. A loop means U=L as **marked tilings**, not just equal isomorphism-class endpoints.
* **Actual complement-line rule of the original metagraph:** L=1−U, not an arbitrary pair. In the gap-indexed digraph this means there is exactly one arrow in each gap pair. Equal bits instead code a missing or bidirected pair. At Hamming distance h between endpoints there are 2^b binom(b,h) ordered pairs, and the transpose quotient divides by two for h>0. At h=0 it fixes every pair.

For N=4 this gives eight tilings, 64 ordered fixed-diagonal squares, and 36 unordered pairs (eight loops and 28 edges), of which only four unordered pairs are complement lines. Without fixing the diagonal there are 512 squares, eight completions per ordered pair. The two equal-sized strict triangles plus diagonal, and the older adjacent-size tilings with the diagonal built into the larger triangle, are distinct splittings of the same bit budget.

## The marked incidence is essential, even for a trace of a square

For any binary A,
\[
 \mathrm{tr}(A^2)=\sum_i d_i+2\sum_{i<j}U_{ij}L_{ij}.
\]
The missing statistic is the actual pairwise overlap, not the individual populations or the individual isomorphism classes. Already at N=4, use bit order (0→2,0→3,1→3), attach the forward spine 0→1→2→3, and regard bit one as the forward comparison. Tilings t=100 and s=010 (bits written in the displayed order) both belong to the unique strong four-class. Each has one occupied bit. The edge (t,t) has off-diagonal two-step trace contribution 2, while (t,s) has 0, although their endpoint classes and populations match. An unmarked metagraph loop and a marked self-pair are different.

A simultaneous permutation of the m gaps permutes the cells and swaps U and L just on pairs whose order is reversed. This is not two independent permutations of the tiling labels. Over a directed matrix category, the two copies must share the intermediate gap index under composition. Forgetting that alignment loses the very contraction that computes (AB)_ij=∑_k A_ik B_kj.

## Multiplication and the reflexive diagonal: two exact boundaries

Arithmetic products generally cease to be binary or reflexive on the diagonal. The diagonal quotient is not an arithmetic multiplication congruence: even for reflexive binary inputs P=I+E_12 and Q=I+E_21, PQ and QP have the same off-diagonal entries but different diagonals. A subsequent multiplication by I+E_12 reads the difference in its (1,2) output. In general one common known probe I+R with R a cyclic column-shift permutation matrix (m≥2) recovers **all** missing diagonal entries from offdiag(A(I+R)) and offdiag(A): subtract the baseline, then each original diagonal entry has moved off the diagonal. Thus a universally valid arithmetic state for arbitrary completions cannot compress those m independent binary bits away. In contrast Boolean multiplication of genuinely reflexive inputs stays reflexive, so dropping the fixed ones on this submonoid preserves reachability composition. There is no contradiction: arithmetic counts routes while Boolean composition only checks existence.

Conversely, the off-diagonal multiplication problem with marked endpoints is not a weaker tensor problem merely because its input diagonals are fixed. For m-by-m X,Y embed them as the (1,2) and (2,3) blocks of 3m-by-3m matrices I+E(X),I+F(Y), all other variable entries zero. The (1,3) block of the product is exactly XY; the same block of the reverse product is zero. The construction works for binary inputs in arithmetic or Boolean multiplication and for weighted entries in the appropriate matrix algebra. Both inputs at binary weights correspond to genuine ordered pairs of tilings. Thus fixed reflexive loops plus complete shared-label composition still contain ordinary matrix multiplication, with constant-factor overhead in order. The tiling dictionary alone gives no numerical improvement in an exponent.
