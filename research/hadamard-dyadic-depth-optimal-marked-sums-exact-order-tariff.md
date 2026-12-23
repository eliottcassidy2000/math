# Exact depth-optimal sum circuits with disjoint marked intervals

23 December 2026, mathematical pass 160. [Note 160 README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000160-circuit-size-to-depth/README.md) motivates the distinction between a circuit's depth and repeated work. Only the purely mathematical size/depth question is used. No claim about its general circuit theorem, oracle constructions, or other applications.

Work in the free commutative semigroup on N=2^D distinct inputs, so a gate adds two nonempty formal sums, and all coefficients are nonnegative integers. Require the complete sum and the sums of disjoint nonempty marked subsets S_i of sizes k_i. Depth is maximum number of gates from an input to an output. We insist on the information-theoretic minimum possible depth D for the complete sum. Let pc(k) denote binary popcount.

**Theorem (unrestricted commutative order).** The exact minimum total gate count is

    N-1 + sum_i (pc(k_i)-1).

**Theorem (ordered noncommutative variant).** Instead use the free semigroup of words on the N inputs in a fixed order, with concatenation gates, full word output and disjoint marked contiguous subwords I_i. Let c(I_i) be the number of maximal dyadic intervals contained in I_i, using the original complete binary tree on the N positions. Exact minimum total gate count at depth D is

    N-1 + sum_i (c(I_i)-1).

**Proof.** The complete output's unfolded expression uses every input exactly once: repetition would create a coefficient at least two (or repeat a letter). Thus the reachable subcircuit is a binary tree on exactly N leaves and N-1 internal gates. Its depth at most D and N=2^D force every leaf depth D (a full perfect binary tree). Each node supports exactly a dyadic-size set, and within any target the maximal subtree supports constitute a disjoint cover of its leaves. A target expression cut at precomputed complete-tree nodes needs at least c-1 new gates if c is the number of maximal contained subtrees: any way of assembling it must use at least c tree-node pieces, since no contained node meets two different maximal subtrees. Different marked sets have disjoint supports, so none of their nonempty extra gates can overlap. Conversely assemble each set from its maximal contained tree nodes, pruning other leaves and suppressing unary ancestors in the perfect tree. The resulting additional expression has exactly c-1 binary gates and depth at most D, including the time of the reused tree nodes. For arbitrary commutative sets the subtree leaf sizes are powers of two summing to k_i, so c>=pc(k_i). These lower bounds are simultaneously achieved by choosing the full tree leaf labeling: take the binary expansion of each k_i and of the unmarked remainder, allocate that collection of dyadic-size pieces from largest to smallest to aligned blocks of the complete tree, then label each block by its named input set. The total size is N, so descending-size aligned packing always fits. In the ordered word world there is no permutation of leaves; the only allowed labeling is their original order, and the maximal dyadic interval cover is forced. This proves both.

**Sharp order surcharge for one interval.** For 1<=k<=N/2, the minimum over positions of c(I) is pc(k), and its maximum is

    pc(k)+max(0,floor(log_2 k)-tau(k)),

where tau(k) is the number of trailing ones of the binary expansion of k. Thus an adversarially located interval of length 2^h uses h additional gates beyond the free-order optimum (when N>=2^(h+1)); an interval of length 2^h-1 never pays extra, regardless of location.

Proof: an aligned prefix [0,k) attains the minimum. A non-dyadic interval splits across the midpoint of its smallest enclosing dyadic interval into a suffix of length a and prefix of length b, a+b=k, with exact cover counts pc(a),pc(b). A dyadic interval has count 1 and cannot improve the maximum. Any positive split a+b=k fits across the root's midpoint when k<=N/2. For binary addition a+b=k, pc(a)+pc(b)=pc(k)+number of carries. Carrying cannot begin in a trailing-one position until an incoming carry exists; it can start at the lowest zero position tau(k) below the highest one, continue through every subsequent lower position, and terminate at the leading one. Choose the two summand digits at each position to realize exactly that carry chain: before it starts split each output bit without carry; at its start use 1+1; during it use digit sums 1 or 2 according to output 0 or 1, and at the highest bit use 0+0. If k consists solely of ones no carry is possible. The maximal carry count is therefore max(0,floor(log_2 k)-tau(k)).

For N=64, a misaligned eight-site interval can need four pieces rather than one, giving a three-gate surcharge at the same depth six. Intervals of size 7 always need exactly three pieces; their absolute extra gate count is two, but the position cannot make it worse. Thus the geometric memory depends on powers of two and the trailing-one seam, not only cardinality. The same law applies to disjoint row partitions of a marked Ferrers or multiplication-table strip, whereas overlapping targets may share new gates and need further analysis.

**Audit.** 700,073 intervals at D=1,...,10 checked by independent recursive tree cover and greedy aligned decomposition. For D<=9 and k<=N/2, 131,327 shifted intervals checked for the sharp min/max formula. Zero failures.

## Roots and scope

- [Exact Ferrers rank repair and balanced blocks](https://github.com/eliottcassidy2000/math/commit/14fe6519ddda035fede5dcc5b2dba86eb6ceddb6): consecutive shapes versus arbitrary blocks matter.
- [Ordered path-union balanced cut tariff](https://github.com/eliottcassidy2000/math/commit/42eec031538a8120d70c05afb08d29023ac97eae): a second exact resource measure on ordered cuts.
- [Euclid b-ary marked-leaf Ferrers cover](https://github.com/eliottcassidy2000/math/commit/cbb30ff10c89a81ffecf6c6fae5751a6523c16c4): prefix occupancy controls complement pieces, not just total marks.
- [Fermat's dyadic deletion rank](https://github.com/eliottcassidy2000/math/commit/79d4b093): binary address information controls a different exact rank tariff.

These are exact noncancelling sum/word circuits, not arbitrary Boolean circuit depth-size bounds.