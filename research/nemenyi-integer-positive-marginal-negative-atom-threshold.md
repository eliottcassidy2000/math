# Exact mass threshold for multiple hidden negative atoms

Let F be a finite tuple support, and let signed integer weights w on F have total M. Assume all joint marginal cells of order at most r are nonnegative, including total, with r>=2. Say the support is unary-injective if the map from real weights to all named unary marginals has trivial kernel. All pairwise-forest supports have this property; sharp forest supports have a colored block-tree carrier.

## I. General unary-injective supports

The [low-total lemma](https://github.com/eliottcassidy2000/math/commit/a47389dffad70c60df197138af604bb96ea098ea) says M<r implies w>=0. Brief proof: zero-total fibers vanish because their unary marginals, read using two coordinates, are all zero and injectivity is hereditary. A nonconstant coordinate on the nonzero support gives at least two positive-total integer fibers. A negative fiber has inherited order r-1 and total at most M-1<r-1. Induct (order 1 with total 0 follows directly from unary injectivity). If no coordinate varies, the support is a singleton.

If M<2(r-1), there can be at most ONE negative atom. Indeed two different negative words differ in some coordinate; both of their fibers would have total >=r-1 by the low-total lemma at order r-1.

At the first possible total M=r, r>=3, **every nonpositive certificate is a duplicate-coordinate star** on its nonzero support. For each varying coordinate, the fiber of the unique negative word has total >=r-1; the other nonzero fibers together have total <=1. They must form precisely one fiber of total 1 and, since r-1>=2, that fiber is a positive singleton of weight 1. Consequently every other nonzero word has weight +1; every varying coordinate distinguishes exactly one of them from the negative word. Equivalently the positive words have pairwise disjoint nonempty sets of differing coordinate positions. If the negative word has weight -a, there are r+a positive words. Conversely any such star with r+a leaves of weight 1 and center -a passes every order-r test, since at most r leaves can be separated from the center. This classification applies to arbitrary unary-injective supports, not just forests.

More generally let t be the number of negative atoms. Every binary coordinate-subset decision tree partitioning the support into k nonempty leaves, each containing a negative, with depths d_j<=r-1, gives M >= sum_j(r-d_j). Such tests inherit lower-order positivity by summing marginal cells and injectivity by restriction. For 1<=k<=min(t,r), splitting selected coordinate values until k negative-containing leaves are obtained gives the universal bound

    M >= k r - (k-1)(k+2)/2,

since sum leaf depths of a k-leaf binary tree is at most (k-1)(k+2)/2 (induct on the two child sizes, or maximize by a comb). This is a lower bound, not asserted sharp for arbitrary supports.

## II. Sharp forest carriers: exact threshold

For the class of sharp pairwise-forest families with any alphabet sizes, the minimum total M allowing at least t negative atoms while all order-r marginals remain nonnegative is EXACTLY

    M_min(r,t) = 2 + (r-2) min(t,r+1),   r>=2, t>=1.

The sharp examples already use binary alphabets, with precisely t negative atoms.

### Lower bound by physical cuts

In a colored block tree choose a spanning tree within each block. Each unary symbolic fiber is a connected subtree after deleting its color edges; thus deleting all edges of any set of coordinates partitions into precisely the associated joint fibers. If a connected subtree component is separated by b specified edges, it is a union of fibers for their at most b colors. The restriction to that component has nonnegative marginals of order at most r-b, by reading the boundary colors along with the requested subset and summing those cells contained in the component. Its support is still unary-injective. In particular if b<=r its total is nonnegative, and if it contains a negative atom and b<r, it has total >=r-b by the low-total lemma.

Take k=min(t,r+1). Remove k-1 tree edges so every resulting component contains a negative atom; possible inductively by splitting a component with two negative vertices along their unique path. Each component boundary b_j<=k-1<=r. Its total is at least r-b_j, including the b_j=r case which just asserts nonnegative total. Each cut contributes two boundary edges, so

    M >= sum_j(r-b_j) = kr-2(k-1)=2+(r-2)k.

No assumption that the t negative words are independent is used.

### Sharp constructions

Use a binary word tree with distinct coordinate per edge (rooted words record the edge cuts), which is always a sharp pairwise-forest support. Its order-r cells are components after at most r tree-edge cuts.

For 1<=t<=r+1, take a path of t hubs, attach private leaves making every hub have degree r+1, weight each hub -1 and each leaf +1. Total leaf count=(r-1)t+2 and M=(r-2)t+2. A component containing j>=1 hubs is connected on those hubs and has weight (r-2)j+2-b where b is its boundary edge count, by the tree degree sum. This is >=0 for b<=r. Any component containing only a leaf is positive.

For t>=r+2 put u=t-1, take one central hub connected to u satellite hubs, each satellite carrying r private leaves. Weight every satellite -1, every leaf +1, and central hub (r-u)(r-1)<0. Total M=r(r-1), independent of t. A component containing the central hub loses at most r-1 mass per cut edge: cutting a whole satellite branch removes r-1, cutting a leaf removes 1. Its mass is at least M-r(r-1)=0. A satellite component without center has at least one leaf after at most r cuts (one cut was spent separating its parent), so its mass is >=0; isolated leaf is positive. This completes the exact threshold, including r=2.

In particular once M reaches r(r-1) there is no bound on the number of negative atoms over sharp supports of arbitrary size. Below M=2r-2, at most one negative atom is possible on ANY unary-injective support. For r=3 the exact tree thresholds for t=1,2,3,4,5,... are 3,4,5,6,6,...; for r=4 they are 4,6,8,10,12,12,...

## III. Replay

Enumerate all cut-edge subsets of size <=r, compute connected components and sum integer weights. Checked all above path-hub constructions for r=2..5, t=1..r+1, plus central-hub examples t=r+2 for all four r and t=r+4 for r<=4. Across these 25 constructions, 860449 cut subsets, zero negative observed components. This is an illustration of the proof rather than its basis.

## IV. Archive translations

* [AS-C07 shared two-scale witness](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-witness-multiscale-probes/archive-notes.md): the lower bound charges both ends of the same physical cut, not unrelated local certificates.
* [Integral tensor generation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/integral-tensor-generation/archive-notes.md): hereditary unary injectivity is an exact finite saturation condition; the extra integer normalization is what forces small-total positivity. Rational weights have no analogous total threshold by scaling.
* [Marked Hadamard row-deck completion](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-row-deck-completion/archive-notes.md): the classification at M=r identifies the hidden carrier, a unique negative center and private mark blocks, whereas the multihub example is an explicit transition to widespread ambiguity.

The threshold concerns signed marginal certificates with a sharp carrier. It does not imply that a physical Erdős #151 interface is such a carrier or solve an unrestricted conjecture.