# The r=2 to r=3 transition: exponential primitive positive-marginal rays

Consider a finite word tree with one independent binary coordinate per edge. A set of coordinate reads specifies an edge deletion, its nonempty cells being the resulting components. Let C_r(T) be the closed cone of real signed vertex weights whose all order <=r marginals are nonnegative. Write M for total and x_e for outward subtree weight on a rooted tree. The map between these variables and vertex weights is integral and invertible.

## 1. Local certificate, including a median-root simplification

For arbitrary root, membership for r>=2 is exactly the following:

- 0<=x_e<=M on every edge.
- At each nonroot vertex, the sum of the largest r-1 child-subtree totals (or all if fewer) is <= its entering subtree total.
- At EVERY vertex, the sum of the largest r child-subtree totals (or all if fewer) is <=M.

Necessity cuts the corresponding child edges and, for the second condition, the entering edge. For sufficiency, a component separated from the root has one entering edge and an antichain of <=r-1 cut edges below it. The second condition propagates inductively: an antichain of <=r-1 in a subtree has sum at most its entering total, grouping into at most r-1 child branches. For a root-containing component, cut an outward antichain of <=r edges. If there is more than one cut, at their least common ancestor each participating branch contains <=r-1 cuts, so its contribution is bounded by its entering mass. The third condition at that ancestor bounds their sum by M. One cut uses the first condition. This proves exactness in O(N log N), without enumerating all joint tables.

The third test at nonroot vertices is unnecessary IF the root is a signed median, namely every outward subtree has total <=M/2. Such a median always exists for weights satisfying two-cut nonnegativity: heavy edge-sides (mass>M/2) pairwise meet since two disjoint such sides would leave negative mass after two cuts; subtree Helly gives a common word. Choose that word as root. Then every outward side is <=M/2. At a nonroot vertex top-r sum <=r/(r-1) times the top-(r-1) sum <=rM/[2(r-1)]<=M. Thus only the root top-r test and the nonroot top-(r-1) tests are needed in this median chart. This is not true at an arbitrary root. For example at r=2, M=1, root leaf and a center with two further leaf children, all three subtree weights 1 obey the entering-cap and root test, but cutting the two child edges leaves weight -1.

## 2. No bounded-total integer generators once r>=3

For every r>=2 and h>=1, form the rooted tree T_(r,h) of height h with r+1 children at the root, r children at each other nonleaf, and all leaves at depth h. Give each depth-j edge entering j the outward total

    x_j=(r-1)^(h-j),  1<=j<=h,

and set M=r(r-1)^(h-1). Leaf weights are +1. Nonroot internal weights are -(r-1)^(h-j-1) at depth j; root weight is -(r-1)^(h-1). In particular every internal vertex is genuinely negative. These weights satisfy the median local certificate: x_1=M/r<=M/2, root top-r sum is M, and each other internal vertex has top-(r-1) sum exactly its entering total. Thus all r-order marginals are nonnegative.

**Theorem.** This is a primitive integral extreme ray of C_r(T_(r,h)). Moreover it is indecomposable into two nonzero integral feasible records.

Proof: at the root, cutting ANY r of its r+1 child edges gives a zero-mass root component. These are legitimate supporting linear inequalities of C_r, whose simultaneous equality forces all r+1 child totals equal and M=r times their value. At each nonroot internal vertex, cut its entering edge plus ANY r-1 child edges. The component of that vertex has weight zero. The simultaneous equality of all these inequalities forces those r child totals equal and the incoming value (r-1) times a child value. Propagate these equations from the root to all leaves; the solution space is exactly one-dimensional, with the given weights as a nonzero generator. As M>=0 on C_r and this ray has M>0, the common zero face is precisely the nonnegative ray. It is extreme. Leaf weights +1 ensure primitive integrality. If it is a sum of feasible integral records, every active supporting inequality is zero in each record. Each record is therefore a nonnegative scalar multiple of the generator, and its leaf weight forces that scalar integral. A sum of two nonzero integer multiples cannot give leaf weight 1.

For fixed r>=3, h grows and the primitive mass r(r-1)^(h-1) grows exponentially in height. So there is NO bound depending just on r for total mass of indecomposable integral generators on binary sharp carriers. This sharply contrasts with the r=2 curvature layers (mass two): choose a median, outward x_e is nonincreasing and <=floor(M/2), and the superlevel edge sets give nested connected subtrees. Each subtree has curvature 2-deg, total two, and cuts measure its indicator, giving the exact layer decomposition plus one point if M odd. The primitive family above is then just one such layer.

Also the height growth is genuine, not a rank alias: both coordinate dimension and tree size grow, but every unary reconstruction remains saturated and exact. For r>=3 even a hypothetical uniform integer generation theorem restricted to this class fails.

## 3. Finite checks

Independent component-sum enumeration on (r,h)=(2,1),(2,3),(3,1),(3,2),(3,3),(4,1),(4,2),(5,1),(5,2), all edge subsets of size <=r. Totals are 2,2,3,6,12,4,12,5,20. 483504 exact cut tests, zero negative cells. The primitive ray proof is all-depth, independent of this replay.

## 4. Archive dictionary

* [AS-C13 degree-two vs branching, Berggren parabolic spine](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/moore-cycle-vs-branching/archive-notes.md): the r=3 branch is literally a parent plus three children, where two retained child slots force multiplication by 2. At r=2 one retained child yields multiplication by 1.
* [AS-C08 height vs precision](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/height-volume-envelope/archive-notes.md): exact primitive mass escalates as height grows, despite completely lossless unary rank. This is a finite integral height mechanism, not an absolute-shtuka height inequality.
* [Mac Lane pentagon coherence versus cost](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/coherence-vs-cost/archive-notes.md): simultaneous tight local constraints, not independently chosen tight witnesses, force a global one-dimensional face.

This continues the [multiple-negative-atom threshold](https://github.com/eliottcassidy2000/math/commit/de51a590585a74cea185a0c302790e62169586a7): an arbitrarily large number of negatives appears at total r(r-1), but the new theorem says that some primitive certificates require vastly larger total. These are different optimization problems. No unrestricted Erdős or absolute-shtuka conjecture is asserted solved.