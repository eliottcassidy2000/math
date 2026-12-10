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

## Sharp uniform threshold: codimension n−2, with flexible inertia basis

The matroid formula above upgrades the zero-overhead guarantee to the sharp uniform bound **codim L ≤ n−2** (among realizable L, with a flexible rather than prescribed inertia basis).

Indeed for every nonzero v∈E, the star v∧V has dimension n−1. Under this codimension bound it intersects L in at least one nonzero row. Thus every projective inertia mark outside a proper F≤E is carried by a decomposable line of D_out(F). If a=dim D_out(F), there are at most (p^a−1)/(p−1) such lines, and each carries at most p+1 projective marks (the lines of its underlying two-plane). For any proper F the number of outside projective inertia marks is at least p^(r−1). If a≤r−2, then
    (p+1)(p^(r−2)−1)/(p−1) < p^(r−1)
for every odd p. This contradicts the covering, so a≥r−1. Whenever F is nonzero and proper this already gives a≥r−dim F; F=E is automatic. At F=0, D_out(0)=L by realizability and dim L≥r under the codimension bound (n≥3, with n=2 trivial). The exact criterion therefore gives no overhead.

The hyperplane example in the preceding section shows sharpness at codimension n−1. Thus the earlier square-root bound is useful only for prescribing the inertia basis in advance: if the marking is allowed to adapt to L, the full uniform range stops exactly one step before a whole star can disappear.

### Why a prescribed basis really is different

For n≥4 write V=U⊕W with dim U=2 and W=F_(p^(n−2)), and identify U with a two-dimensional F_p-subspace of W. Define L by killing the multiplication map μ:U⊗W→W on the mixed-wedge component, leaving both pure wedge components free. This has codimension n−2. It is realizable: with u_1,u_2 a basis of U, the decomposable rows
    (u_1+u_1 b) ∧ (u_2+u_2 b),     b∈W
use pairs (u_i,u_i b) in U⊕W; their mixed components u_1⊗u_2 b−u_2⊗u_1 b fill ker μ, since the map from b is injective and ker μ has dimension n−2. Their pure components can be subtracted using decomposable rows already available in Λ²U and Λ²W. This spans all of L.

Take an inertia hyperplane containing U and a prescribed basis whose first two marks are u_1,u_2. A row with either of those marks lies in Λ²U: the mixed component is u_i⊗w and μ(u_i⊗w)=u_i w, which vanishes only for w=0. Thus their two rows cannot be independent. A bank of exactly dim L sites is impossible for this specified basis, even though the flexible-basis theorem gives exactly dim L sites for the same obstruction space and hyperplane.

## Sharp prescribed-basis threshold: codimension n−3

In fact the fixed-basis square-root estimate can also be replaced, by **codim L ≤ n−3**, which is sharp for n≥4 by the multiplication example. This time the proof uses literal wedge coordinate incidence, not projective coverage.

Extend the prescribed inertia basis to a basis of V and use its exterior basis as coordinates. For any subset I of prescribed directions let A=Σ_(i∈I)(U_i∩L). Choose a pivot coordinate set P of size dim A, so restriction to P is injective on A. For each i∈I, U_i∩L consists of vectors supported on exterior coordinates incident to i and has dimension at least n−1−codim L. Restricted to P it is still injective, so at least n−1−codim L pivot coordinates are incident to i. A pivot wedge coordinate is incident to at most two of the selected directions. Therefore
    2 dim A ≥ |I| (n−1−codim L).
When codim L≤n−3 this is the full Rado condition for the prescribed basis. Extend the independent marked rows to a decomposable basis as above. At n−2 the preceding example fails for a prescribed basis but not for a flexible one. Thus the one-codimension gap between the prescribed and flexible marking thresholds is exact.
