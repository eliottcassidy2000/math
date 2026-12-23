# Single-copy error-detecting tags for a near-full unlabelled tournament cube

2026-12-23. Extends the peer's quaternary duplicated-tag induced cube and [note 168](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000168-unique-sink-query-lower-bound). We read the source's construction, history comparison/acyclic unique sink proof, persistent witness/prediction mechanism, round lower bound and objective encoding. No Lean rerun; use its oracle theorem as stated, not as a statement of intrinsic tournament optimization hardness.

**Theorem.** For all sufficiently large n, the ordinary unlabelled tournament single-arc-flip metagraph on N=n+2t+5 vertices contains an induced hypercube of dimension binom(n,2), where t is the smallest even integer with binom(t,t/2)≥n. In particular the overhead is 2 log_2 n + log_2 log_2 n + O(1), improving the previous duplicated-tag construction's leading overhead. The same marked board admits induced faces fixing data arcs.

## A tag tournament with no near-relabeling

For sufficiently large t there exists a tournament R on t sites such that every nonidentity permutation σ has Hamming arc distance ≥2 from R to σR. To see this choose a uniformly random tournament. For σ moving k≥2 vertices let M=binom(t,2). Its action on unordered pairs fixes at most binom(t−k,2)+k/2 pairs. The number of moved pairs is at least k(2t−k−2)/2. If c is the number of unordered-pair orbits, M−c≥k(2t−k−2)/4 since every moved orbit has size ≥2.

For any fixed possible disagreement pattern of size 0 or 1 between R and σR, the orientation bits on each orbit are constrained by signed equalities, so at most two choices per orbit remain. There are M+1 such patterns. Thus the probability of any nonidentity permutation with distance at most one is bounded above by
 (M+1) Σ_(k=2)^t t^k 2^[−k(2t−k−2)/4]
 ≤ (M+1) Σ_(k=2)^t [t·2^{−(t−2)/4}]^k,
which tends to zero. This proves existence and also implies rigidity. We need not search for such an R on the n data sites; it is a single fixed logarithmic-size anchor component. Flipping one arc of R cannot produce any tournament isomorphic to R (identity is distance zero, every other relabeling distance at least two).

## Construction using one tag copy

Choose n different constant-weight t/2 binary words of length t by taking complementary pairs plus one unused word if n is odd. Such a choice exists because the central binomial coefficient is even for positive even t and ≥n. Each column has between floor(n/2) and ceil(n/2) ones. Label n data vertices by these words. Use t tag vertices carrying R, and an odd anchor shore of a=t+5 vertices carrying any fixed regular tournament. Every anchor beats every data vertex; every tag beats every anchor. Orient a data–tag arc toward the tag if its bit is 1. Choose the data–data arcs freely.

An anchor has score n+(a−1)/2=n+t/2+2. A data vertex has score ≤n−1+t/2. A tag has score ≤ceil(n/2)+t−1+a=ceil(n/2)+2t+4, hence below n+t/2−1 for all sufficiently large n. Therefore anchors are identified by score ≥n+t/2+1, even after any one arc flip. Among other vertices the tags beat all anchors and data lose to all anchors, hence the two shores remain identifiable by majority adjacency to anchors even after one flip. On the original board the rigid R uniquely names tag positions, and the distinct word readings uniquely name all data vertices.

Thus any isomorphism between original coded tournaments must fix all data names and all tag names (anchor permutations are immaterial). This proves injectivity onto isomorphism classes.

## Inducedness

Consider any single arc flip of a coded board which might be isomorphic to another coded board. The anchor, data and tag shores are still distinguished by the same tests above. A tag–tag flip replaces R by a nonisomorphic tag tournament. An anchor–anchor flip spoils regularity on that shore. Flipping an anchor–data or anchor–tag arc violates the required complete direction between those shores. A data–tag flip changes exactly one data vertex's address weight to t/2±1. This cannot be any valid address even under a permutation of tag names. Consequently only a data–data flip can connect two coded classes; conversely each such flip connects exactly the corresponding cube neighbors. This proves inducedness.

By Stirling's estimate t=log_2 n+(1/2)log_2 log_2 n+O(1), proving the overhead assertion. A fixed slice of data arcs is an induced face. The source's unique-sink query lower bound therefore transfers to arbitrary acyclic face-wise unique-sink orientations on these named induced cubes with a suitable oracle. It is NOT a lower bound for optimizing a prescribed invariant such as Hamilton-path count or for ordinary linear programming.

## Cross-prime marked invariant

The preceding [all-prime pinned spine theorem](https://github.com/eliottcassidy2000/math/commit/d3390b55d99cbb178a8cf1fb299aa70086a5c5f8) applies to this compressed gadget as well: a degree-maximal monomial supported on k distinct data vertices cannot be contributed by a k-subset involving a tag or anchor. Hence the true unlabelled transitive-count invariant retains its characteristic-dependent lower degree on this induced cube without duplicate tags. This is a concrete overlap between the source's oracle geometry, the peer's marked encoding, and the algebraic invariant itself.
