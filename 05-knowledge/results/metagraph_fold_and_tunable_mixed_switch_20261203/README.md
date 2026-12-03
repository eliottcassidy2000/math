# A rank-one reflection fold and physically tunable mixed arc responses

## What the 7 and 21 examples count

The ordinary Hamiltonian-path counts 7 and 21 are forbidden at every tournament order (as distinguished from [Chan–Pak's remaining surjectivity conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf)). The [exact 7- and 21-path examples](../moore_class_paths_and_odd_spectra_20261203/PATHS.md) are the numbers of **Hoffman–Singleton-compatible Hamiltonian paths** of two 51-vertex tournaments. Their compatible path sets are a seven-vertex chain and a 7-by-3 rectangle under the indicated three-position moves. The same source supplies a Petersen-compatible 7 set. Their ordinary counts are different.

For a self-converse tournament let alpha be an involutive antiautomorphism. Such an alpha exists: the group of automorphisms has odd order (an involutive automorphism would swap the ends of some arc), and the group including the anti-maps has double its order. Every alpha has at most one fixed vertex. Reversal of a Hamiltonian path followed by alpha is an involution on the paths. In the diagonal Moore decoding the paired path gives the graph with reversed vertex labels. At odd Moore degrees 3,7,57 the decoded graph order is even, so a fixed path requires a fixed-point-free involution of that graph. A Moore graph cannot have one: a swapped nonadjacent pair would have a fixed common neighbor, so all swapped pairs would be edges; any edge outside that matching makes a square with its image. Thus the compatible subset is even, while the full set is odd. Both exact odd compatible counts, 7 and 21, therefore force an ordinary class distinct from its converse.

**New near-Moore separation.** Even without a completion theorem, no girth-at-least-five graph on 3250 vertices of max degree 57 and at most 24 missing edges relative to 92625 can admit a free involution. In particular the marked edge deficits 7 and 21 are excluded from reflection-fixed path presentations under the degree cap.

For proof, let d=57, h be the edge deficit, and divide the vertices into 1625 involution-pairs. Call a pairs internally adjacent and b pairs internally nonadjacent. An edge between two different pairs occurs in a two-edge matching by symmetry; both possible matchings at once would make a square. There are no edges between two internally adjacent pairs since even one matching would close a square using the two internal edges. In an internally nonadjacent pair the common-neighbor count is even, hence zero. Its two vertices miss each other at distance two. So each such orbit is either deficient or has a deficient neighbor, since a regular vertex with regular neighbors would reach all vertices in two steps. The sum of the orbit degree deficits is h and each deficient orbit accounts for at most d nonadjacent orbits (counting itself if applicable). Hence b≤dh.

Let c be the number of edges of the quotient from adjacent pairs to nonadjacent pairs. It satisfies 56a−h≤c≤56a. Any two adjacent pairs have at most two common neighbors in the quotient: from a fixed representative of one to the other each two-hop intermediate orbit supplies a unique endpoint, and repetitions make a square. Counting pairs of neighbors over the b intermediate orbits and using Cauchy gives c²≤b(c+2a(a−1)). For h≤24 we have a≥257, b≤1368 and c>0. Dividing by a² yields the false inequality
    (56−24/257)² ≤ 1368·(2+56/257).
The exact difference is 6041104/66049>0. This excludes only the fixed-path class of presentations, not general near-Moore graphs.

## Resolve the reflection fold into individual bits

The [prior half-system transfer](../../../01-canon/theorems/THM-583-palindromic-count-is-half-system-hampath-count.md) keeps one signed representative per pair, with the other half of a fixed path forced. Here is a further exact simplification, valid in both even and odd tournament order.

Write each transposed orbit as (i,0),(i,1). The binary arc block from pair i to pair j is

    [p    q  ]
    [1−q  1−p].

Its rank over the integers is one. It either has a single winning row (the sign in i controls the step), or a single winning column (the sign in j controls the step). Orient an ordinary quotient arc i→j if i is the controlling pair, and attach the preferred sign at that tail. Traversing the quotient arc requires that sign; traversing against it requires the opposite sign, also at the tail. The final pair has one terminal sign constraint, either to beat its partner at even tournament order or to beat the central fixed point at odd order.

For any ordered itinerary of pair labels, lay down these unary constraints and reject conflicts. A valid itinerary with r maximal runs of backward quotient arcs contributes exactly 2^r fixed paths: a free sign occurs precisely at the start of each backward run, and two constraints land at its end. With all arcs forward there is a unique sign word. It follows that the odd terms are exactly the ordinary Hamiltonian paths of the quotient. This supplies a signed integer refinement of the inherited odd-parity result, rather than replacing the older parity theorem.

The growing data are explicit. In the specified-involution model, adding a transposed pair adds one direction bit and one preferred-sign bit per old pair, one internal arc, and one additional arc choice if a central vertex is fixed. Thus for m pairs and epsilon in {0,1} central vertices the number of labelled tournaments respecting the specified involution multiplies by 2^(2m+1+epsilon) when adding a pair. This counts the input data, not unmarked class nodes. For any self-converse class, all antiautomorphic involutions are conjugate by automorphisms (Sylow 2); a fixed path determines its own involution uniquely. Consequently the exact reflection-fixed tiling count of the class is the alpha-fixed path count divided by |C_Aut(T)(alpha)|. This separates the growth of the sheets from the class quotient. The ratio is odd since the denominator is odd.

## Ordinary arc cubes: what can carry a mixed response

For two marked arcs e,f, write H00,H10,H01,H11 for their literal reversal square, without identifying corners just because their counts agree. The mixed correction is Delta=H11−H10−H01+H00. Every Hamilton path avoiding either flipped unordered pair cancels. If the two arcs meet and initially form a directed segment, the only surviving paths are those traversing that segment at corner 00 or its reverse at 11, and all contribute positively. If the two arcs initially both enter or both leave the shared vertex, the surviving paths are at the other two corners and the sign is nonpositive. This gives a fixed-sign test independent of order and the rest of the tournament.

More generally, for any set of flipped pairs, the full mixed difference cancels every path not using all flipped pairs. Thus it is zero unless their undirected graph is a linear forest (disjoint paths, no branching or cycles). For a surviving forest each component must be traversed as one block in one of two directions. Reversing a block of l edges changes the sign by (−1)^l. This gives a signed contraction formula and zero tests for arbitrary high-dimensional flip cubes. A contraction may have bidirectional or missing edges across the block, so its count is not automatically another tournament count. Taking the converse quotient can identify corners of a cube; the physical flips must be tracked before that collapse.

## Fixed separate gains with a variable mixed correction

Use body 0,...,4 with arcs 0→1,2→0,0→3,0→4,1→2,1→3,4→1,3→2,4→2,4→3, and add a nonempty transitive k-chain X with {0,1}→X→{2,3,4}. Flip e=0→4 and f=4→2. Count body permutations with a nonempty selection of gaps for runs through X (include both end gaps); keep legal strings. At the four corners, the exact counts of one, two and three runs are

    00 (27,21,4)   10 (23,21,4)   01 (29,21,4)   11 (33,25,4).

No fourth run is possible because each noninitial run must be entered from 0 or 1. Each skeleton with j runs expands by j!S(k,j), the number of onto allocations of the k ordered chain vertices to j ordered nonempty slots. Therefore if B=4·3^k+9·2^k−3 the four ordinary Hamiltonian counts are
    (B, B−4, B+2, B−2+4·2^k).
The separate gains stay exactly −4 and +2 while the mixed correction grows as 4·2^k. The first two squares are (27,23,29,33) and (69,65,71,83).

The companion negative example has body arcs 1→0,2→0,0→3,2→1,3→1,3→2 and uniform contacts 0→X→{1,2,3}. Flip 2→1 and 3→1. Its skeletons have (one,two) runs (11,6),(11,6),(13,6),(9,5). The four heights are (6·2^k−1,6·2^k−1,6·2^k+1,5·2^k−1). Thus it holds separate gains 0,+2 while tuning the mixed response −2^k.

In the positive template X may instead be any tournament with the same uniform exterior contacts. A j-run skeleton receives R_j(X), the count of ordered covers of X by j nonempty directed paths. The separate gains are −4H(X),+2H(X), and the mixed correction is 4B(X), where B(X)=2H(X)+R_2(X) counts two named path slots with empties allowed. At fixed H(X)=h this still cannot cover arbitrary corrections: B multiplies under ordered joins, and the strong components multiply the ordinary counts. A nontrivial strong component has a Hamilton cycle and at least its order many Hamilton paths (one rotation per site). Thus with h fixed there are finitely many possibilities for the nontrivial strong components. Singleton components simply multiply B by 2. This interface gives a finite union of geometric progressions, not all gaps or Chan–Pak.

Audit: node audit.js verifies the run coefficient tables, the 24-edge geometric inequality, and 1,500 even/odd rank-one folded controls against direct signed-half enumeration.
