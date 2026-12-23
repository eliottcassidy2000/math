# Sharp fault budgets for punctured binary trees: parity of the separation cost

2026-12-23. Combines [all-forest marginal-bank distance](https://github.com/eliottcassidy2000/math/commit/86ad599fd3e4a63ef9dc6c1da774fd991d79ada2) with [binary tree support classification](https://github.com/eliottcassidy2000/math/commit/350a64f7f4f8bdf6719a1e64f142ff290b016975). Here we solve the minimum number of unary table reads for arbitrary lie/erasure budgets on the full binary exception, and a second exact law for joint tables on a star.

After contracting equivalent/complementary coordinates, let T be the natural-join tree with one distinct binary color per edge. Let S be its true support: it contains every leaf, may omit only degree>=3 vertices, and has at least two words. Reading a unary coordinate repeats the corresponding tree edge. A bank of x_e copies per edge has scalar distance twice the minimum terminal-terminal weighted distance. This is because the differing coordinates of two words are exactly their path edges. Copies of equivalent coordinates are interchangeable for this optimization. For scalar t lies and e erasures require minimum weighted distance k=ceil((2t+e+1)/2). For whole-table faults use k=2t+e+1 instead.

## Exact unary budget

Split each selected terminal v into one terminal leaf in each incident branch: in other words, each connected component of T minus S, together with all its incident terminal edges, is one region, and each edge between two terminals is its own region. Let b_R be the number of terminal leaves of region R. Every region has b_R>=2 because all leaves of T were selected, and every pair of terminals whose path has no other terminal lies inside one region. Any longer terminal path is a concatenation of these constraints. Write k=2h or 2h+1. The exact minimum total unary reads is

    sum_R  h b_R                     (k even),
    sum_R [h b_R + b_R - 1]           (k odd).

For b_R=2 both expressions reduce to k. This includes arbitrary omitted-branch sets and arbitrary multiplicities.

Proof, first for one region with b>=3. An upper construction for even k places h on every pendant edge and zero on the others. For odd k place h on a chosen pendant edge and h+1 on every other pendant edge. Every leaf-pair distance is at least k. The b=2 path case is immediate.

For the lower bound interpret integer edge lengths by contracting all zero-length edges and subdividing each positive-length edge into unit edges. The b terminal vertices remain distinct when k>=1. For even k=2h, the radius h closed balls at distinct terminals have disjoint edge sets: if a unit edge were in both, both endpoints would be within h of both centers, forcing a terminal distance <=2h-1 in a tree. Each ball contains at least h edges because the path to another terminal has length >=2h. Thus at least bh unit edges. For odd k=2h+1 the radius h balls are vertex-disjoint and connected, each with at least h edges. After contracting them, the remaining tree connects b distinct points and hence has at least b-1 edges. This proves the extra integrality tariff. For k=1 the argument simply gives b-1; k=0 is empty. Regions have disjoint edges, so summing is valid.

Consequences: with a sharp unpunctured binary tree, all regions are individual edges, and budget is d*k. For a star with b leaves retained and center omitted, the budget is b*k/2 for even k, and b*(k+1)/2-1 for odd k. At k=2 (one scalar lie, zero erasures), the omitted center halves the unary budget versus the complete star; no repetition at all is required. The same region calculation quantifies the savings on arbitrary trees. For odd k the unavoidable b-1 extra connections are exactly the cost of a tree on the radius-h terminal islands; the fractional lower bound ceil(bk/2) can be much too optimistic.

## Joint tables at arity r: exact one-lie star

Suppose S consists of b>=2 leaves of a binary star, no center, and tables can contain at most r distinct varying colors (r>=1; assume r<=b). For k=2 the exact minimum number of tables is

    max(2, ceil(2b/(r+1))).

A leaf corresponds to one color. Its signature is the subset of tables including that color. For every two distinct leaves the union of their signatures must have size >=2. Thus at most one zero signature, and if it exists all others have size >=2. Otherwise singleton signatures must be distinct, so at most T leaves consume one slot and all others consume >=2. Since there are <=rT slots, b<=floor(T(r+1)/2); even with a zero signature b<=1+floor(rT/2)<=floor(T(r+1)/2) for T>=2. At least two tables are necessary.

For attainability, if b<=T assign one distinct singleton per leaf. Else fill T singleton slots, one at each table. Pair the remaining (r-1) copies of each table label into pairs of distinct labels; since T>=2, the maximum single-label count is <=half the total, and floor(T(r-1)/2) pairs are possible. Each pair is a double signature for one extra leaf; repetitions of double signatures are allowed since their union already has size two. Assign any needed subset of these pairs. This respects capacity and all terminal distances. For b=6, unary cost6, arity2 optimum4, arity3 optimum3, and arity5 optimum2. Retaining the center would instead require ceil(2b/r) full tables.

The two laws are about physical tables (not linear combinations or adaptive bit queries), and are independent of the alphabet labels' values.

## Archive crosswalk

* [Unanchored one-lie tree](https://github.com/eliottcassidy2000/math/commit/dba52210f48b7f0c4d85c6029a4b635ee8533ef5) uses an adaptive span-query model. Here a parity-dependent terminal island price is exact for fixed unary table repetition.
* [Affine hyperplane erasure frontier](https://github.com/eliottcassidy2000/abstract-structures/commit/8b174a721935fefc2c230a7044f1457406a953b6) retains physical points after erased reads; here the path-cover integer lower bound explains why terminal geometry, not total information dimension, sets the read budget.
* [39-path Walsh sign-orbit chart](https://github.com/eliottcassidy2000/math/commit/2c8b0b8c8a6734e1e42334616f5b338c17d0c2c6) separates path coordinate differences from arbitrary linear queries. The sharp star realizes a one-lie correcting unary bank even though the sharp whole tree cannot.
* The peer binary sphere theorem makes a star's omitted-center support a sphere; the new fixed-bank fault savings come from the exact same omitted vertex, independently of whether the simplicial complex has homology.

No general computational or prime conjecture resolution is implied.
