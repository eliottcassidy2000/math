# Rank 36, square-sum observers, and the Vitali atom

## Recovery: the precise part of the old idea

The earliest explicit strand recovered in the pinned [113-document discovery index](../vitali_recovery_index_20261011.md) is the [March 13 Fourier/score observer](../../01-canon/theorems/THM-164-fourier-cycle-bridge.md), followed by the [March 21 Vitali Atom reflection](../../07-reflections/the-vitali-atom.md). The latter is historical analogy with a maintained scope correction. The June covering-depth, July continuation, and October strong-atom work are traced in [the historical ledger](../strong_atom_continuation_vitali_20261026/HISTORY.md) and [the October recovery](../vitali_atom_recovery_20261011.md). The transferable mechanism is exact: an observer can merge configurations whose possible next operations differ. No finite observer collision here proves nonmeasurability of a set of reals.

## Square-sum order 36: exact finite observer gap

Let Q_n have vertices 1 through n, edges when the sum is a square. The old [staircase and forest calculation](STAIRCASE-FOREST-FIVE-RANKS.md) gives Q36 with 57 edges and 31 undirected Hamilton cycles. Their complements are 21-edge forests with 15 components. The vertex 36 has exactly the neighbors 13 and 28 (sums 49 and 64), and 13+28=41 is not square. Removing 36 therefore identifies all 31 cycles with Hamilton paths of Q35 having endpoints 13 and 28. **None** is obtained by inserting 36 in one edge of a Q35 cycle. This is a port change, not a monotone extension of the smaller cycle list.

The 31 cycles use 56 of the 57 edges; (6,30) is never used and 14 edges are used by every cycle. Over F2 their affine span in the edge coordinates has dimension 13, hence has 8192 elements versus just 31 actual cycles. Local XOR compatibility is strictly weaker than being a single Hamilton cycle. Nearby sizes already show that 36 is not a monotone phase transition:

| n | edges | Hamilton cycles | affine rank of cycle masks |
|---:|---:|---:|---:|
| 32 | 46 | 1 | 0 |
| 33 | 49 | 1 | 0 |
| 34 | 52 | 11 | 8 |
| 35 | 55 | 57 | 14 |
| 36 | 57 | 31 | 13 |
| 37 | 59 | 20 | 15 |
| 38 | 61 | 25 | 14 |
| 39 | 63 | 50 | 18 |

An edge membership question is one binary probe. At 36 the **minimum adaptive worst-case depth is 5**, while the **minimum fixed probe bank is 7**. One fixed optimal bank is (1,35),(2,34),(3,22),(4,12),(5,11),(5,20),(15,21). The lower bound 5 is information-theoretic; ruling out fixed banks of five or six requires the exact board. There are only 31 distinct nonconstant edge columns up to complement. In the proof replay, for a current candidate subset S recursively choose a column that splits S, requiring both child subsets to succeed with one fewer question; impossible if |S|>2^remaining. For fixed banks enumerate columns without re-use and prune as soon as any remaining fibre exceeds 2^remaining, then test if all fibres are singletons. The adaptive solver starts with (1,35) splitting the 31 possibilities; the fixed solver rejects sizes 5,6 and accepts the seven edges shown. These are membership-probe bounds, not unrestricted bit-compression bounds.

A particularly literal finite “atom”: the histogram of used square sums has 16 values; the forest component-size profile has nine. Keeping both still gives only 26 observed values, with five two-cycle fibres. In one such fibre the two cycles differ by the swaps
```
remove (5,11),(31,33),(7,29),(9,16),(14,35);
add    (5,31),(7,9),(11,14),(16,33),(29,35).
```
The two edge sets exchange exactly the same shell multiset, and the residual forests have the same component sizes. A named edge probe sees what both aggregate reports miss. For a full certificate generate the cycles by depth-first simple paths from 1, accepting closure only when the second vertex is smaller than the last. Encode each cycle as an edge mask. The two paths here are
```
1,8,17,32,4,5,11,25,24,12,13,36,28,21,15,10,26,23,2,34,30,19,6,3,33,31,18,7,29,20,16,9,27,22,14,35
1,8,17,32,4,5,31,18,7,9,27,22,14,11,25,24,12,13,36,28,21,15,10,26,23,2,34,30,19,6,3,33,16,20,29,35
```

## Arithmetic: a quantitative price of confusing congruence with a lift

For S_d(j)=binom(j+d−1,d) with j≥1 (and S_d(0)=0), the tuple-count exponent of one-from-each 2,3,6 is exactly 1; 18 and 36 raise it to 13/12. Requiring a common index for ranks 18 and 36 costs 1/18, leaving 37/36. Requiring a common index for ranks 6 and 18 costs 1/6, leaving 11/12 even with the five ranks. The resulting represented set has density zero, regardless of how well a finite search might look. This separates a relatively inexpensive high-rank synchronization from a provably fatal lower-rank one.

More generally define the congruence lifting height of an alphabet modulo m as the largest, over target residues, of its least represented nonnegative integer in that residue. The [triangular-plus-tetrahedral alphabet](MIXED-SIMPLEX-BASES.md) hits every residue of every modulus. Nevertheless its lifting height is at least a constant times m^(6/5): at height X there are only O(X^(5/6)) candidate pairs, so at least m such pairs require X≥c m^(6/5). The same lower bound holds after adding any fixed finite offset shelf, with the constant allowed to depend on the shelf. This is a quantitative arithmetic version of the scope-corrected Vitali warning: all congruence observations can report success while the exact least witness escapes the observed scale. In contrast, the lower bound becomes only linear or weaker once the tuple budget reaches or exceeds 1, so it does not refute the full critical or supercritical one-from-each bases.

## New finite shelf result: 36 can share the same index

Through 250,000,000 the base ranks 2,3,6 leave 5,371,904 holes. The following fixed positive-offset banks each fill **every** hole (offset zero is always available for the rest):
```
rank 18 only:          1, 19, 190, 1330
rank 36 only:          1, 37, 703, 9139
same index at 18,36:   2, 56, 893, 783047
```
In the third row the allowed common indices are 1,2,3,6 (also 0). All three banks are minimum size among the indicated offset alphabets on this interval: each needs four positive offsets, and there are respectively 14,13,7 minimum banks. Offset 2 is mandatory for the diagonal shelf: target 117 has no base representation, and subtracting the only other available offset at that size, 56, leaves the base hole 61; subtracting 2 leaves 115, with indices (2,7,3). The rank-36 first real jump is S36(2)−S36(1)=37−1=36; on the diagonal the corresponding move is 2→56. These are index statements, not identities between the dimension 36 and the graph's vertex label.

Replay for shelf optimality: use a bitset for all rank-2 and rank-3 sums and OR its translates by every sixth-rank value. Generate all admissible higher offsets no larger than 250,000,000, using the positive values of S18, S36, or S18(j)+S36(j) respectively. For each set bit of the complement of the base bitset inside the tested interval, record the mask of offsets whose subtraction lands on the base. Deduplicate masks and enumerate banks by the least number of positive offsets that hit every mask. The mask counts are respectively 3511,259,263; the least sizes and minimizer counts are as above. This is a finite support result, not an asymptotic universality theorem.

In contrast, tying ranks 6 and 18 (while leaving 36 free) still covers every residue modulo every fixed modulus, because the tied index and the rank-36 index can both be zero. Yet it misses a density-one set, by exponent 11/12; its worst congruence lifting height is at least c m^(12/11). Thus the qualitative profinite picture cannot distinguish the two ties. The finite improvement of the high-index tie and the unconditional failure of the lower tie must be kept separate.

The common thread is **which choices can be coupled without losing the ability to lift**. At Q36 the two aggregate observations still merge five pairs, but a named edge probe can separate them. On the arithmetic side the top two indices can be coupled on a long verified interval, while coupling a lower index provably loses almost all exact targets despite passing every congruence test. Neither result acquires a stronger scope just because both carry the numeral 36.
