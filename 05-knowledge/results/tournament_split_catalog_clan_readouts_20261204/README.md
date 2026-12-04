# Tournament split catalog: the two 3→5 moves, prime births, and concealed reversals

This continues the [mod-9 quintic and eight-basin obstruction](../profinite_cube_basin_eight_board_quintic_20261204/README.md), [the 3→6 triangle partition law](../square_sum_curvature_torsion_triangle_partitions_20261204/README.md), and [the three-fibre mod-9 tiling chart](../twenty_aliquot_mod9_clock_and_tilings_20261204/README.md). Here a module (also called a clan) is a vertex set which all exterior vertices see uniformly. The quotient of a module partition records all directions between modules; the child tournaments record the internal directions.

## 1. A taxonomy of splits

1. **Ordered assembly.** The strongly connected components of a non-strong tournament occur in a canonical order. Their Hamiltonian path totals multiply. It is not the same as splitting a vertex of a cyclic quotient.
2. **Module substitution.** Replace a quotient vertex by a tournament, keeping all external comparisons uniform. For a strong tournament the maximal proper modules give the canonical prime quotient in [Gallai's decomposition](https://koreascience.or.kr/article/JAKO201115037885385.pdf#page=6). A prime tournament itself has only singleton children. Thus the quotient and the child types, placed up to quotient automorphism, form a recursive isomorphism description.
3. **Interface rupture.** If a comparison across a former fibre ceases to be uniform, the old fibre need not be a module. A new prime quotient may be born; nontrivial module substitution alone cannot generate a prime tournament.
4. **Converse and readout splitting.** A class may split into two converse classes or remain self-converse; this is an action on class descriptions, not adding vertices. Reversing just one module sits between global converse and a generic arc flip: it can give a new class without changing any unmarked path/cycle readout.

The two 3→5 Hensel pictures become two *substitution shapes* only if the lifted vertices are made modules. On a directed triangle the central triple is (3,1,1) and the outer split is (1,2,2). The quotients have no named central vertex before a reflection axis is specified. There are precisely three split classes: in (3,1,1) the triple can be transitive or cyclic; (1,2,2) has unique internal directions up to isomorphism. All are self-converse. This is the exact count of strong decomposable isomorphism classes of order five; the other three strong classes there are prime.

## 2. A run polynomial and the exact five-vertex data

For a child U let F_U(r) count ordered covers of its vertices by r nonempty directed paths, with path order and order within each path both retained. In a Hamiltonian path of Q[U_1,…,U_m], compress maximal consecutive runs in each module to their quotient labels. The run word has distinct neighboring labels connected by the quotient arc. If label i appears r_i times, expanding this word multiplies the factors F_Ui(r_i). This gives an exact transfer from quotient word counts and child profiles to H. Cutting the skeleton into several ordered walks gives the corresponding transfer for all F_U(r).

For Q a directed triangle, the run polynomial for words using all three labels (markers x,y,z) is
`xyz(3+x+y+z+xy+yz+zx)/(1−xyz)`.
There are three possible starts at length 3s, each label can be the extra run at 3s+1, and each pair can supply the extras at 3s+2. Inserting child weights gives a path formula symmetric under all permutations of the three children, although only the cyclic permutations are quotient automorphisms. This difference gives converse-order collisions once the three child types are distinct.

The six strong classes on five vertices, using a backward-chord mask along the fixed path 0→1→2→3→4 (chords in lexicographic order), are:

| mask | root | H | tilings | reflection-fixed tilings |
|---:|---|---:|---:|---:|
| 4 | central triple transitive | 9 | 9 | 1 |
| 12 | central triple cyclic | 15 | 5 | 1 |
| 6 | outer pair split | 11 | 11 | 3 |
| 5 | prime | 9 | 9 | 3 |
| 13 | prime | 13 | 13 | 3 |
| 22 | prime | 15 | 3 | 3 |

For the central triple each of the three starting labels contributes F_U(1) if the quotient word has one run per child; only the split label can start the four-run word, contributing F_U(2)=6. Thus H=3F_U(1)+6, giving 9 or 15. The outer pair split gives 3+4+4=11 from 3,4,5 runs. The cyclic central child has an internal rotation of order three. Its 15 paths nonetheless give only five presentations. In the earlier size-five metagraph it is a five-tiling node distinct from the ordered five-tiling nodes.

**The two nines** have the same score multiset (1,1,2,3,3), H=9, and tiling count 9. The split one has three cyclic triples through the same pair, giving cyclic-triple incidence degrees (1,1,1,3,3); the prime one has degrees (1,1,2,2,3). Reflection-fixed tilings distinguish them as one versus three. No numerical torsion labeling is needed for this distinction.

**Interface audit.** From the outer-split mask 6, one arc flip reaches each of the three prime classes: flip {2,3} for H=9, {1,3} or {2,4} for H=13, or {1,4} for H=15 (0-based labels). The central transitive mask 4 reaches only the prime 9 in one flip; the central cyclic mask 12 reaches only the prime 13. This counts changes to the underlying tournament, not the metagraph's global complement operation. It makes the outer split a particularly small source of prime births.

## 3. Exact root census and short generating functions

Enumerating fixed-path presentations gives the following complete finite census.

| n | all classes | strong | prime (n≥3) | triangle root | self-converse triangle root |
|---:|---:|---:|---:|---:|---:|
|3|2|1|1|1|1|
|4|4|1|0|1|1|
|5|12|6|3|3|3|
|6|56|35|15|9|3|
|7|456|353|197|26|12|
|8|6880|6008|4008|104|16|

Replay method: scan the 2^binom(n−1,2) chord masks. At each unseen mask enumerate its directed Hamiltonian paths and mark the chord words obtained by relabeling along those paths. These are exactly its isomorphism fibre. Detect strong connectivity by reachability. For strong tournaments enumerate all proper subsets, retain those seen uniformly by every outside vertex, and record the maximal modules and their quotient. A fixed tiling stays unchanged when the path-label order is reversed and the tournament conversed. For the one-flip audit, after flipping a raw arc find its first Hamiltonian path and recanonicalize the mask over all presentations.

Let B(x) enumerate nonempty tournament types and R(x) the nonempty self-converse types. The ordinary generating function for triangle-rooted types is `(B(x)^3+2B(x^3))/3`, by the action of the three cyclic rotations. The self-converse triangle-rooted series is **R(x)B(x²)**. A reflection fixes one child that must be self-converse and exchanges two children that must be each other's converse. Any qualifying triple has exactly one axis up to cyclic placement unless all three children are identical and self-converse, in which case the three choices give the same tuple. At six vertices the (3,2,1) child choices yield a converse pair with H=23 when the size-three child is transitive, and a converse pair with H=33 when cyclic.

For arbitrary prime root Q substitute B(x^d) into the d-cycle variable of the cycle index of Aut(Q). The strong series is the singleton plus the sum of these prime-root terms. All tournaments are ordered sequences of strong types. This is exact and recursive, but requires determining the prime quotients; it is not a finite closed classification of them.

## 4. A complete test for what all unmarked readouts remember

If M is a module, reverse every internal arc of M, leaving all other arcs fixed. There is a direct bijection on paths and cycles, or on collections of them, that preserves every component's vertex support and length. In each path or cycle reverse each maximal contiguous run in M. If a cycle is entirely inside M, reverse its cyclic order. Every cross-run edge remains valid because its direction depends only on the exterior vertex and which side of the module it is on, not the changed internal endpoint. The operation is involutive. It also preserves marked endpoints outside M. The same construction on directed cyclic walks preserves rotations and repetitions, hence preserves individual primitive closed-walk length counts. This does not give the converse from scalar zeta alone.

In fact on a fixed labeled ground set the following are equivalent:
- all induced-subtournament Hamiltonian-path counts agree on matching vertex subsets;
- all cyclic three-vertex supports agree;
- the tournaments differ by a sequence of local module reversals;
- all support-indexed unmarked path and cycle pack counts agree.

Three-subset H is 1 or 3 and detects precisely the cyclic-triangle supports. The equivalence of those supports with local module reversal is the [Boussaïri–Ille–Lopez–Thomassé inversion theorem](https://www.sciencedirect.com/science/article/pii/S0012365X03002449), also discussed in this [primary follow-up on principal minors](https://arxiv.org/abs/2105.02715). The run bijection gives the full readout equivalence. So collecting these unmarked counts at every size still cannot recover a tournament up to isomorphism, even though it recovers exactly the cyclic-triple hypergraph.

An explicit infinite separation: let A=C3⊕{z} (a directed triangle followed by a sink), take any fixed strong T0 of order five, and recursively form T_(wε)=C3[T_w,A^ε,1], where A^ε is A or its converse. The three top modules have distinct sizes and are canonical, so at depth k all 2^k tournaments on 5+5k vertices are pairwise nonisomorphic. They are strongly connected. No two are converse within this family for k≥1: a converse reverses the cyclic quotient, and the distinct top module sizes force any identification to preserve each role. Every flip is inside one of k disjoint A modules which stay modules in the final board. Consequently every one of the 2^k tournaments has identical unmarked path and cycle readouts, even on named supports.

There is also a sharp endpoint-marker budget for this family. If a set of marker sites misses any A module, its orientation flip is invisible to every support-indexed path-cover statistic using only endpoints outside that module. Thus at least k marked sites are needed. Mark the distinguished singleton z in each A and ask for Hamiltonian paths of that four-site support beginning at z: its count is zero when z is the sink and three when it is the source. So k sites suffice for this precise model. This supplies a reason to put one real probe inside each split packet rather than more probes at its unchanged outer boundary.

Already at seven vertices, C3 with child orders 1,2,4, using either orientation of A and either cyclic order of the distinct child types, gives four nonisomorphic boards in two converse pairs with a common path-cover profile. The verified profile (r=1,…,7) is (69,930,4770,12720,18960,15120,5040). These are obstructions to over-compressing tournament structure, not to the existence of a tournament of a given Hamiltonian total.
