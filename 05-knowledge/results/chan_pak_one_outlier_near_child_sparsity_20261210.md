# Near-doubling parents are sparse even before requiring both children

December 10, 2026. Uses the [one-outlier binary reversal register](harmonic_chan_pak_one_outlier_binary_register_20261210.md), the [common square parents with two children](https://github.com/eliottcassidy2000/math/commit/4773c95a46d05b92cb8b0b8052e2d5d6739b5d67), and the [one-outlier supply obstruction](https://github.com/eliottcassidy2000/math/commit/f16f7e75c58227f0b6a6dfcd0bcb41c5925211dd). The answer is not just that a fixed padding cut can stall. Even allowing a chosen insertion position anywhere in the backbone, few one-outlier parents can make either near-doubling move by one insertion.

Let \(A(X)\) count distinct parent totals \(H\le X\) for which a one-outlier presentation admits **at least one** child \(2H-1\) or \(2H+1\) by inserting one backbone vertex, with no other edge changes. Let \(B(X)\) count those admitting both children by the two choices of bit at the **same** seam. Then
\[
 A(X)\ll X^{3/4},\qquad B(X)\ll X^{1/2}.
\]
The same bounds hold for the number of normalized parent words. These are upper bounds, not proposed true exponents. They leave room for the infinite square family but rule out an almost-everywhere one-outlier binary recursion, even at the level of finding just one child.

## Normalize, and price the two sides of an insertion

For a word w, let \(N(w)=\sum_i w_i2^{i-1}\), \(R(w)=\sum_i w_i2^{-i}\), \(Q(w)=\sum_{j<i}w_iw_j2^{i-j-1}\), and \(J(w)=\sum_i w_iw_{i+1}\). The count formula is
\[
 H(w)=\mathbf1_{w_1=0}+N(w)-Q(w)-J(w).
\]
Use \(H(\emptyset)=1\). Strip leading ones (ordinary sources) and trailing zeros (ordinary sinks). Apart from the trivial transitive case, a normalized word starts in 0 and ends in 1. This normalization does not conceal nontrivial near-doubling branches. For example, insert 0 within the leading ones and strip the ones before the insertion. If any old leading ones remain, the situation is prepending 0 to a word v starting in 1 and still containing the nontrivial normalized part. The defect is then \(H(0v)-2H(v)=1+Q(v)+J(v)\). Since there are at least two ones and the first and final are separated by a zero somewhere, this is greater than 1. Similarly, inserting 1 within the trailing zeros gives no near-doubling by reverse-complement duality, and inserting the already existing external padding bit leaves H unchanged. So it suffices to count normalized parent words.

Write \(w=UV\). Let u be the last bit of U and v the first of V, taking them to be zero on the empty sides for the next formula. Direct subtraction of two copies of the old count from the count after inserting a zero gives
\[
          H(U0V)-2H(UV)=Q(V)+J(V)+2uv-H(U).
\]
For instance, the \(N(V)\) and cross-block pair terms double and cancel, the internal V pair terms were formerly counted twice, and the insertion deletes its old adjacent correction uv. For the empty prefix the expression follows directly from the count formula. Inserting a 1 is the reverse-complement counterpart of inserting a 0, so only this defect needs to be bounded.

## A local multiplicity bound from the reversal coordinates

For fixed normalized length a, the number of words with one specified count is \(O(2^{a/2})\), uniformly in that count. Indeed \(Q(w)=N(w)R(w)+O(a)\), by summing the floor identity for each marked position (and \(J(w)=O(a)\)). So \(H=N(1-R)+O(a)\). Fix the first \(t=\lceil a/2\rceil\) bits. They determine N modulo \(2^t\) and determine R up to \(2^{-t}\), while \(1-R\ge1/2\). Consequently an exact target H restricts N to an interval of length \(O(2^{a-t}+a)=O(2^t)\). There are O(1) candidates for N in its fixed residue class. Multiplying by the number of prefixes gives the bound. No independence or equidistribution assertion is needed.

## Count any near-child seam

Suppose both U and V contain a one, and V contains at least two. Strip trailing zeros from U (same H) and leading zeros from V (same \(Q+J\)). The active U is then a normalized word of length a; the active V starts and ends in 1, with length b. The sum \(a+b\) is at most the total word length n. One has
\[
 2^{a-2}\le H(U)\le 2^a,\qquad
 2^{b-2}\le Q(V)+J(V)\le2^b .
\]
The lower prefix bound comes from the last update of the binary register with first digit zero, and the lower suffix bound from its two endpoint ones alone. For the upper suffix bound sum \(\sum_{j<i}2^{i-j-1}\) and then the adjacent corrections. If the defect is ±1, these inequalities force \(|a-b|=O(1)\).

Fixing the active V word now leaves only a bounded number of possible \(H(U)\): the sign is ± and the boundary correction is 0 or 2. The multiplicity estimate limits compatible active U words to \(O(2^{a/2})\). The intervening zeros, if any, have length \(n-a-b\) and need not be marked in the parent count. Thus the number of possible parents of length n is at most
\[
 O\!\left(\sum_{a+b\le n,\ |a-b|\le C}2^b2^{a/2}\right)=O(2^{3n/4}).
\]
If U has no one, its H is 1 and a near defect forces \(Q(V)+J(V)\le2\), leaving at most two marks (three already contribute at least four). If V has only one one, the near defect forces \(H(U)\le3\), so any active U has bounded length. If V has no one, the insertion cannot give a near-child for \(H>1\). These exceptional cases give at most polynomially many parent words of length n. Dualize for insertion of a one. Finally \(H\le X\) implies \(n\le\log_2 X+O(1)\), since the normalized last bit's positive gain is \(\gg 2^n\). Summing in n proves \(A(X)\).

## If both children use the same seam

In the [one-slot formula](https://github.com/eliottcassidy2000/math/commit/4773c95a46d05b92cb8b0b8052e2d5d6739b5d67), let g be the prefix G register. The two changes differ by \(g-u-N(V)-v\). Thus two opposite near-doubling children force this quantity to be \(+2\) or \(-2\). For prefix length p and suffix length q in a normalized word, and both lengths positive,
\[
  2^{p-1}+1\le g\le2^p,\qquad 2^{q-1}\le N(V)\le2^q-1 .
\]
Therefore \(p=q+O(1)\), since \(g-N(V)\) must lie in a bounded interval. For fixed U the relation leaves at most four possible integers \(N(V)=g-u-v\pm2\), hence at most four suffixes of the prescribed length. This gives \(O(2^{n/2})\) parents at length n. A seam at an endpoint cannot give both for \(H>1\), because one of its choices adds a source or sink. Summing the geometric bound proves \(B(X)\).

The prior positive-density hole bound is about all one-outlier realizations; this is a different obstruction about their transition graph. The two-child square family is genuine, but no change of insertion seam within the same one-outlier architecture can give these moves to more than a power-saving fraction of parents.
