# Fold probes on tournaments: parity removes the cut ambiguity

The starting point is the [binary fold and closed-word classification](https://github.com/eliottcassidy2000/math/blob/5bb1225e137b17bb07bddd803782b6727d146cf4/05-knowledge/results/tournament_folds_closed_word_binary_two_point_fibers.md). We retain labels, use a fixed uniform diagonal convention, and allow the mirror J to be any involution of the labels. An open probe reads one designated off-diagonal entry. The same folded and closed data as in that theorem are assumed.

## Exact tournament criterion

A nontrivial tournament mate reverses a complete directed cut S|T into mirror-stable regular blocks. Regular tournaments have odd order, since their common outdegree is (m-1)/2. A uniform diagonal adds the same constant everywhere and does not change that criterion. Thus n must be even and each shore must contain an odd number of fixed points of J; all other J-orbits contribute two vertices. Conversely, **every** mirror-stable partition into two odd shores is realized by an ambiguous pair: take any regular tournament on each shore (e.g. the cyclic tournament whose forward differences are 1 through (m-1)/2), then direct the cross arcs uniformly. Consequently the full observations determine every labeled tournament for the ordinary order reversal, at every n: it has no fixed points at even n, and at odd n two odd shores cannot partition n.

One can sharpen the shape description. Each regular tournament is strongly connected: a nontrivial one-way cut would give a source shore of size s and sink shore of size t, with average outdegrees (s-1)/2+t and (t-1)/2 respectively, differing by (s+t)/2. Hence in the exceptional case the two shores are exactly the two strongly connected components. Any tournament with one or at least three strong components is rigid for this observation even under a general mirror.

## Optimal predetermined probes

Make a graph on J-orbits, adding an edge when a prescribed probe compares labels in those orbits. A cut is invisible to the bank exactly if its two shores are unions of connected components of this probe graph.

* Unrestricted binary boards: every nontrivial orbit cut can occur, even if loops are forbidden, by taking zero blocks. Therefore the bank must connect all m orbits, and m-1 probes are necessary and sufficient (m is positive).
* Tournaments, even n: an invisible admissible cut exists precisely if one connected component contains an odd number of mirror-fixed labels. Such a component is itself a valid shore, and its complement is odd because the total number f of fixed labels is even. Conversely, a union of even components is even. Thus the exact criterion is even fixed-label count in every component. Pair the f fixed labels and probe one arc per pair, using f/2 probes. Fewer probes cannot work: at least one fixed label is then untouched and forms an odd singleton component. This is independent of the number of transposed pairs.
* Tournaments, odd n: no probes are needed. With adaptive probes the necessary-and-sufficient worst-case count in either class is one if that class admits any ambiguous pair, zero otherwise.

The one-copy case is demonstrably different. The two folds and first-copy closures cannot detect a uniform cut reversal even with nonregular induced blocks: with the paper's constant-line projection, its difference is a skew gradient with zero diagonal blocks, and mirror stability preserves the folds. Thus for tournaments **every** nontrivial mirror-orbit cut yields an ambiguity at one copy, by taking transitive shores if desired. In particular, even for ordinary reversal one-copy reconstruction requires at least m-1 predetermined probes; full closed information requires none. This lower bound does not assume that all one-copy fibers have size two.

## Chan–Pak counts need no probe, even in the exceptional case

Restrict to any named subset U. Every spanning directed path splits into its contiguous paths in S∩U and T∩U, in that order or the reverse according to the cut direction. Keep the two internal words, swap their concatenation, and use the complete reversed cut. This is a bijection and preserves the vertex set. The empty shore is harmless. Likewise every directed cycle is internal to one shore; hence all cycle packings, with individual lengths and vertex sets marked, stay fixed. For ordered q-slot covers preserve each slot's vertex set and apply the same swap in each slot. These bijections still work after arbitrary independent blow-ups at the named vertices with the same internal replacement at each vertex in both boards: the two expanded shores still form a complete cut.

So all induced Hamiltonian counts, all q-slot counts with named slot supports, and all marked blow-up readings descend to the original observation before any open bit is read. Full reconstruction and reconstruction of the Chan–Pak observable have distinct information budgets. This does not prove spectrum coverage or preserve directed endpoint constraints across the cut.

## Stronger compression: one projection suffices for the counts

Write K=A-A^T, with entries ±1 off the diagonal, and Q=I-11^T/n. Retain only B=QKQ. No mirror, fold, or quadratic return is needed to recover the count observables above. In fact the full fiber of B is precisely the cyclic rotations of the ordered sequence of labeled strong components, with their internal arcs unchanged.

Proof: the difference of any two skew matrices with the same centered block is a gradient, D_ij=u_i-u_j. Here D has entries in {−2,0,2}. A nonconstant real potential satisfying this condition has exactly two levels. The difference therefore reverses one complete cut, so it switches a prefix and a suffix of the original strong-component sequence. Conversely each such reversal gives a gradient and stays in the fiber. Different boundaries give different rotations of the labeled components; if the strong-component sequence has k entries, the fiber has exactly k elements. When the folds are also present, the only allowed boundaries are the ones whose prefix (and hence suffix) is mirror-stable, by commutation of the gradient with J. This also proves the spanning-tree upper bound for one-copy tournament reconstruction.

The centered matrix has a direct local realization: using a fixed reference r, keep K_ij+K_jr+K_ri for all unordered pairs disjoint from r. These are marked triangle circulations, with values ±1 or ±3, and knowing them is exactly equivalent to knowing B. The difference of two matrices agreeing on them satisfies D_ij=D_ir-D_jr, and projecting kills that gradient; conversely gradients cancel from every circulation.

There is also a polynomial-time decoder for the board up to rotation, not an efficient generic Hamiltonian-count algorithm. Given B, fix u_r=0. Any realization has K_ij=B_ij+u_i-u_j and thus each u_i is one of the two numbers ±1−B_ir. For each pair forbid the assignments with B_ij+u_i-u_j outside {−1,1}; each forbidden assignment is one two-literal clause. Every satisfying assignment is a valid tournament with centered projection B; solve the resulting 2-SAT once and count on any recovered representative. A normalized representative can be chosen by rotating the strong-component order so that the component of the least label comes first.

Thus the information discarded by centering is exactly a choice of where to cut the circular order of strong components. Chan–Pak path counts and marked covers never needed that choice.

## Small-order replay and all-order size distribution

Exhaustively grouping the labeled boards by their rooted circulations, and independently computing strong-component counts by transitive closure and Hamiltonian counts by subset DP, gives:

| n | boards | fibers | size : number of fibers |
|---|---:|---:|---|
| 1 | 1 | 1 | 1:1 |
| 2 | 2 | 1 | 2:1 |
| 3 | 8 | 4 | 1:2, 3:2 |
| 4 | 64 | 38 | 1:24, 2:8, 4:6 |
| 5 | 1024 | 728 | 1:544, 2:120, 3:40, 5:24 |
| 6 | 32768 | 26704 | 1:22320, 2:3304, 3:720, 4:240, 6:120 |

Every checked fiber had constant Hamiltonian count and size equal to its strong-component count. In general, if S(z) is the exponential generating series for nonempty strongly connected labeled tournaments, the exponential generating series of size-k fibers is S(z)^k/k: ordered sequences of k disjoint labeled nonempty components admit a free rotation action. The total centered census has series −log(1−S(z)), while the uncompressed tournament census has series 1/(1−S(z)).
