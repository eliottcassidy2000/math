# The exact number of marked tame conductor sites

December 10, 2026. This strengthens [the all-rank tame Plücker result](habiro_plucker_codimension_two_all_ranks_20261210.md). Use its realization model: V=F_p^n, p odd, a marked inertia hyperplane E of rank r=n−1, and an already realizable subspace L⊂Λ²V (its decomposables span it). Nonzero rows are decomposable wedges with one marked inertia direction in E; zero-test sites are allowed. These are tame obstruction spaces, not scalar comparison kernels.

For a subspace F≤E let D_out(F) be the span in L of decomposable rows having at least one valid inertia mark outside F. Then the exact minimum number of conductor sites is
    dim L + max_(F≤E) (r−dim F−dim D_out(F)).
In particular the maximum is nonnegative, and a basis of rows alone suffices if and only if dim D_out(F)≥r−dim F for every F.

Proof: take the finite set of all admissible pairs (nonzero mark, nonzero row), and equip it with two linear matroids, independence of marks and independence of rows. The maximum g of simultaneously independent pairs is, by the matroid-intersection min–max formula, the minimum over subsets A of rank(mark(A))+rank(row(A^c)). Put F=span(mark(A)); then row(A^c) includes D_out(F). Conversely use A equal to all pairs with mark in F for each F. Hence g=min_F (dim F+dim D_out(F)). Any bank of N sites has a subset of dim L independent rows. Their marks must contribute rank at least r−(N−dim L), and therefore g≥r−(N−dim L). Conversely extend a jointly independent g-set to a decomposable row basis, picking any available mark for each new row. Every decomposable row has a mark in the hyperplane E. The marks of this basis have rank exactly g (otherwise one gets a larger jointly independent set), so exactly r−g zero-test sites complete the inertia basis. The tame realization theorem supplies the sites for these particular marked choices.

## A stronger uniform zero-overhead range

Put d=n−codim L. Zero overhead is guaranteed whenever
    binom(d,2) ≥ n−1,  d≥2.
In particular the allowed codimension grows as n−sqrt(2n)+O(1), rather than only about n/2.

In fact fix *any* inertia basis v_1,...,v_r. For k chosen directions the sum of their full stars U_i=v_i∧V has dimension k(n−(k+1)/2). Replacing U_i by U_i∩L costs at most codim L dimensions per chosen i. Thus the sum of the truncated stars has dimension at least k(d−(k+1)/2). For k≤d−1 this is ≥k. For k>d−1 choose any d−1 among them, whose lower bound is binom(d,2)≥r≥k. If fewer than d−1 basis vectors exist, the first estimate covers every subset. Rado's theorem therefore selects independent rows for the prescribed inertia basis, and the remaining rows are obtained by extending to a decomposable basis.

A natural boundary for any uniform theorem is codimension n−1: take L=Λ²U for a hyperplane U≠E. Decomposable rows span L, but their underlying planes lie entirely in U, so their inertia marks span at most E∩U. One zero-test site is necessary and sufficient: choose a basis of E∩U and extend it inside U, then use wedges with a fixed outside vector of U to mark its r−1 basis directions independently. Thus the remaining gap is between n−O(sqrt(n)) and n−2 in codimension, not between n/2 and n−2.
