# A Fano line and an external point as a Chan–Pak carrier

## The marked object and the old Euclid bridge

In the Paley tournament on Z/7 with differences {1,2,4}, the Fano line L={0,1,3} is a directed triangle. Read an external point by the three bits indicating which points of the line beat it. In line order (0,1,3), the four outsiders 2,4,5,6 have masks 110,101,011,000. Converse gives the other four masks. Incidence alone does not pick a mask; the line and point mark the three contacts that have to be retained. See the [F64 Paley packet](../f64_56_63_64_paley_and_fibonacci_fano_20261204/README.md) and [Fano line and cyclic-rotation caution](../collatz_mod6_20260922_paley_fano_octonion_design.md).

The [level-11 point-count construction](../level11_prime_area_2_3_11_20261204/README.md) gives Euclid parameters (4,3) and (11,10). Their difference is one, so their sums 7 and 21 are the odd legs. These are parameter pairs, not path totals. The old [Berggren apex lift](../session256_chan_pak_triples_20261111/SYNTHESIS.md) gives a different physical readout: sorted consecutive parameters (m,n) produce C3[TT_1,TT_n,K1] and count 2^n+1, hence 9 and 1025 for these two pairs. Also keep distinct the [ternary twins construction](../chanpak_ternary_buckets_20261122/BERGGREN.md), in which 7 and 13 label the same triangle, and 21 and 39 label another. Even the full triangle in that quotient forgets a leading digit that decides attainability. No proof of full Chan–Pak is assumed.

## One port: no height and its septuple

Take a directed triangle 0→1→2→0, mark an external vertex z=3 with any three contacts, and replace one marked vertex by a transitive block of length m≥1. An occurrence of the block among maximal runs in a path cannot recur without two different singleton vertices between the runs. Thus at most two runs occur. When it occurs once its cover factor is 1; when it occurs twice the ordered nonempty cover count is B_m=2^m−2. Enumerating the four-letter skeletons (next letter must be an arc and runs of each singleton total one) gives exactly
    H ∈ {3, 2^m+1, 2^(m+1)+1, 3·2^m−1}.
Equivalently the (H at m=1, coefficient of B_m) pairs are (3,0),(3,1),(5,2),(5,3). Therefore the union of the heights is just A_m=2^m+1 and B'_m=3·2^m−1. This union never contains x and 7x together. For 7A_m=A_j and 7B'_m=B'_j, comparing 2-adic valuations gives j=1 for m≥2, already impossible. For either crossed relation, m≥4 forces j=3, also impossible by size. The remaining m≤3 (and m=1 in the uncrossed comparisons) fail by direct evaluation. This is an all-order obstruction to that one-port grammar, not to general tournaments.

## Two ports: one sevenfold channel, and an actual matched prime

Grow two vertices independently into transitive blocks of lengths m,n≥1. An expanded vertex can make at most three runs: after removing the two singletons, no word can return to a letter via the other expanded vertex alone, since their mutual orientation has just one direction. A skeleton with i,j runs has count i!S(m,i) j!S(n,j), because each selected subset of each transitive block has precisely one ascending run order. Put U_m=3^m−3·2^m+3 and B_m=2^m−2. Exhaustion of the eight external-contact masks times the six choices of growing pair gives these coefficient tables, up to swapping the ports:
    coefficients keyed by run pair (11,12,21,22,23,32,33)
    (3,1,1,1,0,0,0)
    (3,0,1,0,0,0,0)
    (5,3,3,7,2,2,2)
    (5,2,3,2,0,0,0)
    (5,2,2,1,0,0,0)
The swapped orientation of row 4 is the sixth ordered table. Replay skeleton generation: start with zero occurrences and append each out-neighbor of the last letter, or any initial letter; cap the two singleton counts at 1 and the other two at 3. Record a skeleton whenever all four counts are positive, but continue until every legal extension is exhausted. Each such word contributes one to its (i,j) coefficient.

Only the third polynomial has a multiple of 7. Since 2^m,3^m mod 7 share period 6, a complete proof is the 6×6 residue check for each table. For the surviving polynomial the successful ordered residue pairs are (4,4),(4,5),(5,4) mod 6; all other rows have empty zero sets. One representative is z→0, 1→z, 2→z, growing 0 and 1. In that case
    H=5+3(B_m+B_n)+7B_m B_n+2(B_m U_n+U_m B_n+U_m U_n).
So the Euclid pair (4,3) gives 1685 and fails divisibility by 7, while (11,10) gives 19739084477=7·19·293·506533. Neither is a witness to a forbidden label. More sharply, nonnegative run-cover coefficients make H nondecreasing in both sizes. The residue test forces the first multiple of 7 at (4,4), giving 6069. The only multiples below H(5,10) are at (4,4),(4,5),(4,10),(4,11) up to port swap: they give 6069, 20237, 5774853, 17454605, all with composite quotient by 7 (respectively divisible by 3,7,3,5). At (5,10) the count is **20677181=7·2953883**, and trial division through the square root verifies 2953883 prime. An independent full subset DP on 17 vertices verifies the upper count.

The lower prime has a one-apex witness with transitive spine and comparison word 10001001111110100011010, where 1 means the apex beats that vertex. Its H is exactly 2953883. An independent evaluation counts internal-apex paths by its last predecessor i (bit 0) and first successor j (bit 1): the contribution is 2^(i−j−1) for j<i, one for j=i+1, and zero otherwise. Add one if the first bit is 1 and one if the last bit is 0 for the apex-at-end cases. This gives an actual p and 7p, with different carriers; no claim is made that they are linked by a single physical switch.

## Proof target

The two-port carrier cannot support a whole Chan–Pak proof as it stands: in every table each active variable has a positive two-run term with the other port occurring once, bounding that length by O(log X) for height ≤X. A variable absent from the response can be suppressed. Thus at most O((log X)²) distinct heights occur up to X. But the mod-7 gate exactly isolates where to add an adaptive ingredient: keep the two-port return and perturb a third port or split a transitive block to vary the absolute height without losing the sevenfold residue. Unlike the unmarked triangle, the external contact mask plus run-cover table is an interface on which to check whether such a move really preserves anything. Compare the [older sevenfold priority and Chan–Pak reduction](../prime_untouchable_chanpak_equivalence_test_20261204/README.md), and the [Chan–Pak statement](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).
