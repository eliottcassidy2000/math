# An integral n-chart seam invisible to all proper charts and every intersection rank

Continue the [intrinsic triple quotient](absolute-shtuka-three-filtration-boolean-gluing-defect.md) and [odd numerical obstruction](https://github.com/eliottcassidy2000/math/blob/d548aa0ca39742172345498978779d1c4fee45c8/research/absolute-shtuka-odd-filtration-gluing-every-proper-chart-passes.md). This example instead has a valid full numerical law at every stage. Only geometric effectivity fails.

Take any unramified Witt DVR O=W(F_(p^f)), integer n≥3, and h≥1. In O^n let L_i=O e_i for i<n and let

    L_n=O(e_1+...+e_(n−1)+p^h e_n).

On each line use the binary flag (full, line, zero). Give the ambient module the standard semilinear Frobenius fixing the coordinate vectors; all coefficients in the construction are σ-fixed. Every proper subfamily splits in a Frobenius-fixed basis, even over every O/p^k. If L_n is present, some axis e_j, j<n is missing. Replacing that e_j by the displayed generator is unimodular, since the replacement's e_j coefficient is 1. All proper sums are therefore free direct summands. In particular every intersection of two or more named lines is zero, also over each truncated ring. The common numerical law puts one unit on each singleton and none elsewhere; all rank tails match the n coordinate flags.

The full sum has Smith factors 1 repeated n−1 times and p^h. The entire transport defect is the canonical cokernel O/(p^h), with its induced Frobenius. At truncation k it is O/(p^min(h,k)); after inverting p it disappears. Relative to coordinate flags, the ambient integral comparison first fails already modulo p. However the **length** of its failure can be arbitrarily large, and charts with h and h+1 are literally identical modulo p^h, with their lengths first distinguishable at p^(h+1). No bounded precision across all such charts recovers the defect length.

At the special fiber the lines are a rank-(n−1) circuit; all strict subfamilies are independent. Thus independent proper geometric splits do not suffice even if one appends every intersection rank and the numerical joint probability law. This does not say the chosen proper bases glue coherently: their data only certify separate effectivity. A candidate geometric descent must track the image lattice of the full addition map ⊕ L_i→V, or an equivalent marked comparison. This is a local Witt model, not an absolute shtuka or a statement about the source's Gaussian path subcategory.
