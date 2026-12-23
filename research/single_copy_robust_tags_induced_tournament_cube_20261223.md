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

## Improved constant-size anchors and local convexity to any fixed radius r

After the first version, the peer [constant-anchor transitive-tag construction](https://github.com/eliottcassidy2000/math/commit/25e26bef6a463da77ffc21377ef28e55b33e1e45) appeared. The same constant-anchor idea combined with a rigid tag graph requires only distance >r in the address code, rather than paying for permutations of the tag order. Here is the improvement.

Fix r≥1. Choose all t tags as before, t even, but choose their fixed tournament R to have distance >r from every nonidentity relabeling. The previous union bound works replacing M+1 by Σ_(j≤r) binom(M,j), polynomial in t for fixed r. Choose n complementary-pair constant-weight words with pairwise distance >r (one extra word if odd n). Greedily select complementary pairs and delete every word within distance r of either word: this obtains at least binom(t,t/2)/(2 Σ_(j≤floor(r/2)) binom(t/2,j)^2) complementary pairs up to rounding. Thus t=log_2 n+(1/2+2floor(r/2))log_2 log_2 n+O_r(1) suffices. For r=1 the full constant-weight layer itself suffices, obtaining t=log_2 n+1/2 log_2 log_2 n+O(1).

Use exactly a=4r+2 anchors, carrying an even near-regular tournament with minimum score 2r. Every anchor beats all data sites. Each tag beats exactly 2r+1 anchors. Pair tags arbitrarily, using complementary (2r+1)-subsets of the anchors for their outgoing anchor arcs, so every anchor beats exactly t/2 tags. The minimum anchor score is n+t/2+2r. Data scores have upper bound n−1+t/2. Tag scores have upper bound ceil(n/2)+t−1+(2r+1), separated for large n. After at most r arbitrary flips anchor membership is still precisely score ≥n+t/2+r. On the other shore, tags have at least r+1 wins against anchors and data have at most r, so both shores remain identified.

Lift any quotient path of length ≤r from a coded board to a labelled sequence of individual arc flips. If its endpoint is coded up to isomorphism then the tag-induced tournament is isomorphic to R and differs by at most r flips. By construction the endpoint permutation fixes tag names, hence no net change of a tag-tag arc. The data word of each position has changed by at most r, so its distance from its original word forces it to name the same data site. Thus the path length is at least the number of changed data arcs. A path between two coded boards at Hamming distance ≤r can always take exactly that many data flips. Every shortest quotient path between them must consequently consist ONLY of those data flips, hence remains inside the coded cube. This proves local geodesic convexity and isometry through radius r with overhead
t+4r+2 = log_2 n+(1/2+2floor(r/2))log_2 log_2 n+O_r(1).
For r=1 this replaces the first version's 2t+5 overhead by t+6. The peer's transitive tags have the virtue of explicitness; the random rigid graph yields a smaller sufficient address distance and the best possible central-layer tag count for r=1 within this particular coding family. No claim of globally minimal spectator count or global geodesic convexity.
