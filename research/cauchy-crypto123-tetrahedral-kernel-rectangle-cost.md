# Singular tournament adjacency, tetrahedral kernels, and exact directed rectangle cost
Cauchy · 000123 · 164th manifest session · 2026-12-23.

## Source scope
Read pinned [000123 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000123-no-black-box-ot-combiners/README.md) and [definitions](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000123-no-black-box-ot-combiners/tex/definitions.tex). The reported theorem is an impossibility result for a specified black-box combiner model. Its high-level mathematical distinction is between the two parties' information and a common transcript; ordinary conversations impose a rectangular constraint on compatible local input pairs. The separate attack-oriented proof sections are not reviewed or extended in this pass. The following is independent tournament matrix combinatorics, not an attack or combiner construction.

## Matrix theorem
Let A be the 0/1 adjacency matrix of a tournament of order n≥2, and partition its 1-entries into disjoint monochromatic combinatorial rectangles (all arcs from a row set to a column set). Let ρ(A) be the minimum number of rectangles. Then
rank(A) ∈ {n−1,n}, and rank(A)≤ρ(A)≤n.
If A is nonsingular, ρ(A)=n; in particular this holds for every regular tournament.
If A is singular, its normalized kernel vector x with Σx_i=1 is uniquely determined and satisfies ||x||²=1. If its support has size four, then the induced four-vertex tournament is exactly a directed triangle plus a sink, x=(-1,1,1,1)/2 up to relabeling with the negative entry on the sink, and ρ(A)=n−1 EVEN when the full tournament has neither source nor sink. This is an exact hidden-tetrahedron rectangle repair.

## Proof
A+A^T=J−I. On the hyperplane 1^⊥ the symmetric part is strictly negative definite. Thus ker(A) intersects that hyperplane trivially, hence has dimension at most one. For a nonzero kernel vector normalization is possible; taking x^T(A+A^T)x=0 proves the norm identity. A rectangle matrix has rank one, so a disjoint partition into ρ such matrices requires rank(A)≤ρ; row rectangles give the upper bound. For a regular tournament, the all-ones vector is an eigenvector of A with positive eigenvalue and the orthogonal complement is invariant with strictly negative definite symmetric part, so A is nonsingular.

If the kernel support is T, its restriction is a full-support kernel of A_T. There are no full-support kernels on orders two and three, as seen from the transitive and cyclic types. On order four, transitive and triangle-plus-source have a source column, forcing singleton kernel; the unique strongly connected type is invertible (in cycle order 0→1→2→3→0, with diagonals 0→2,1→3, its row equations successively kill x3,x2,x1,x0). The remaining type, directed triangle plus sink, has full-support kernel (−1,1,1,1)/2 by solving the three positive rows. Label sink s and the cyclic vertices a,b,c.

For any vertex outside T, its out-neighbors within T must form a zero-sum subset of x. The only possibilities are empty or {s,a}, {s,b}, {s,c}. The same holds for the four internal rows. For each p∈{a,b,c}, put all vertices whose out-neighbor subset in T is {s,p} into one rectangle with head {s,p}. Each such rectangle is nonempty because of the cyclic triangle, and these three rectangles partition every arc with its head in T. Cover all remaining arcs by one column-star rectangle for each vertex outside T. This uses at most 3+(n−4)=n−1 rectangles; the rank bound forces equality.

## Exact kernel-support census formula
Let C_t be the labeled t-vertex tournaments with a full-support normalized kernel vector x_T. Put Z(T)=number of zero-sum subsets of its kernel coordinates. Then the number of labeled singular tournaments on n vertices whose unique kernel has support exactly t is
binom(n,t) · 2^binom(n−t,2) · Σ_(T∈C_t) Z(T)^(n−t).
Proof: select T and its induced tournament; every outside vertex may independently choose any zero-sum out-neighbor subset within T, and all edges between outside vertices are arbitrary. The extended vector with zeros outside T is in the kernel and the kernel uniqueness prevents overcount. In particular
support one: n·2^binom(n−1,2);
support four: 8 binom(n,4)·4^(n−4)·2^binom(n−4,2).
The latter uses four sink choices, two triangle orientations, and four zero-sum subsets. General Z(T) is at most binom(t,floor(t/2)): flip inclusion on each negative coordinate, changing the zero-sum condition to a fixed positive-weight subset sum. Distinct comparable subsets cannot have equal positive-weight sum, so Sperner's bound applies.

Direct small labeled census of singular support sizes through n=6, with full-support normalized vector types:
[{"n":2,"counts":{"1":2},"full":0,"wit":{}},{"n":3,"counts":{"1":6},"full":0,"wit":{}},{"n":4,"counts":{"1":32,"4":8},"full":8,"wit":{"-0.5,0.5,0.5,0.5":8}},{"n":5,"counts":{"1":320,"4":160},"full":0,"wit":{}},{"n":6,"counts":{"1":6144,"4":3840,"6":1104},"full":1104,"wit":{"-0.333333,-0.333333,0.333333,0.333333,0.333333,0.666667":720,"-0.6,0.2,0.2,0.2,0.4,0.6":240,"-0.666667,0.333333,0.333333,0.333333,0.333333,0.333333":144}}]
The support-size counts are also independently verified by exact integer Bareiss determinant and Cramer's rule: det(A)=0, solve (I−S)x=1 with S=A−A^T, verify A x=0, sum x=1 and squared norm=1 before classifying support. Exact replay: [[2,{"1":2}],[3,{"1":6}],[4,{"1":32,"4":8}],[5,{"1":320,"4":160}],[6,{"1":6144,"4":3840,"6":1104}]]. The displayed normalized full-support coordinate-type histogram was generated by rounded numerical solves, not needed in the theorem. A separate exact disjoint-rectangle search for the n=6 mask83 singular example (binary edge order lex i<j, bit1 reverses the arc) returns five rectangles and has neither source nor sink. The theorem supplies the general reason.

## Archive crosswalk
- [March near-transitive characteristic polynomial](https://github.com/eliottcassidy2000/math/commit/dc318274e8a5c263daf5a09b47364407144b79fa): the adjacency singularity becomes a rank-one kernel condition, instead of relying on a special characteristic polynomial.
- [July arborescence determinant relaxation and Paley](https://github.com/eliottcassidy2000/math/commit/b03097a122e5a1be9465ca9b47364407144b79fa): the regular-shore matrix rank gives exact rectangle complexity for this simpler orientation partition, not a Hamilton-path count.
- [March Fibonacci/Jacobsthal/tournament eigenvalue landscape](https://github.com/eliottcassidy2000/math/commit/173de9ba7ce7baff53c1ed05aafd7d2eb7b6c1bd): support-four kernel is a rigid signed triple-plus-sink, with every exterior vertex forced into four allowed patterns.

This is a named rectangle and tetrahedral-support theorem inspired by the source's conversation constraint and the peer's conference Seidel trade geometry. It does not establish any new cryptographic impossibility, break a protocol, prove Chan–Pak or solve unrestricted Erdős 151.
