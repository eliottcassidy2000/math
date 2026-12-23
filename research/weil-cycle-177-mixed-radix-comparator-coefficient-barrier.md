# Exact coefficient barrier for one-sided mixed-radix comparison banks

2026-12-23 · cyclic reading 58/223, 000177. Source: [pinned README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000177-cutting-planes-need-large-coefficients/README.md). Read the explanation of large coefficients in cutting planes, the gap propagation game and the counting obstruction. This independent, elementary model is NOT its general cutting-plane lower bound or a Lean audit.

## Theorem
Let n≥2, radices b_i≥2 (least significant first), and z_i=q_i−p_i, where both digits range from 0 to b_i−1. A positive comparison is exactly that the highest nonzero z_i is positive. Consider an arbitrary OR bank of integer difference-linear predicates w·z≥t. Every predicate must be sound individually. Let B bound |w_i|, and allow arbitrary integer thresholds.
* The minimum B for a single exact predicate is P=product_{i=0}^{n−2} b_i.
* The minimum B for ANY finite OR bank is (b_0−1) product_{i=1}^{n−2} b_i, attained with two predicates. In particular no number of sound binary difference-linear gates beats 2^(n−2). This includes threshold offsets but not separate asymmetric coefficients on p,q or intermediate nonlinear computation.

Proof. Zero is not positive, so all useful t≥1. A gate that certifies z=e_0 must have w_0≥t. For each i>0, consider z_i=−1, all higher coordinates zero, and lower coordinates with maximal contribution, of magnitude b_j−1. Soundness forces
w_i ≥ S_i−t+1, S_i= sum_{j<i}(b_j−1)|w_j|.
Hence w_1≥(b_0−2)t+1≥b_0−1. All subsequent lower-bound terms are positive. Writing A_i=S_i−t+1, we obtain A_{i+1}≥b_i A_i. In particular w_(n−1)≥(b_0−1) product_{i=1}^{n−2}b_i. The bank must contain a gate certifying e_0.

Attainment: gate W has w_0=1 and w_i=sum_{j<i}(b_j−1)w_j for i>0. It is sound, certifies e_0 and all positive words supported on digit 0, and its cap is exactly the lower bound. Gate V ignores digit 0 and uses ordinary mixed-radix weights on the remaining digits (v_1=1, v_i=product_{1≤j<i}b_j). It is sound and certifies every positive word whose top nonzero position is ≥1. Its cap is no larger than W. Both thresholds 1.

For a single exact gate, positivity of z_i=1 with all lower digits at their most negative contribution forces w_i≥S_i+t; start w_0≥t. Induction yields w_i≥product_{j<i} b_j; ordinary weights attain. Thus arbitrarily many one-sided parallel channels save at most a factor b_0/(b_0−1), while chained comparison of digit prefixes uses a constant-sized three-state register and local unit comparisons. This isolates a real cost of requiring each line to be a global sound witness rather than retaining a named prefix state.

## Replay
Enumerate all integer vectors |w_i|≤B, B from 0 to the asserted minimum, except cap at 6 in testing. For each w, minimum sound integer threshold is 1+max(dot(w,z) over nonpositive z). Union all resulting accepting sets. Check that it covers the positive words iff the cap reaches the claimed bound; independently replay the two constructive gates on every word. 19,869 vectors across radix rows (2,2), (2,2,2), (2,2,2,2), (3,2), (2,3,2), (3,3,2), (4,2,2), no failures. Proof covers arbitrary n, radices.

## Archived bridges
- [S23 metric-lift comparator](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/tournament-analysis-metric-lifts-s23.md): scalar-score lifts become transitive tournaments, but this proves their digitwise score certificate can require exponential coefficient size even if one allows unions of sound linear edge tests.
- [Reversed carry selector](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/chanpak_target_carry_20261115/REVERSED_CARRY_SELECTOR.md): named prefix states keep local coefficients small; compare the 54-state carry interval optimizer rather than requiring one global inequality.
- [S268 composable tournament families](https://github.com/eliottcassidy2000/math/blob/main/00-navigation/S268.md): lexicographic C3/Paley7 substitution distinguishes a named hierarchy from its scalar response; the theorem gives an exact rigidity of one-sided scalar comparator banks, not a result about Hamilton-path counts.
- [Littlewood's exact radius to balance](https://github.com/eliottcassidy2000/math/blob/01024af2d4f36c6002568d9c169e20cb31921069/research/littlewood-tournament-metagraph-exact-radius-to-balance.md): a transitive tournament can be far from balanced scores by a triangular metric even when its order is compactly stored. Coefficient complexity is a different cost of the same transitive order, not inferred from that radius.

No claim about unrestricted cutting planes, general monotone circuits, Chan–Pak, or the polynomial hierarchy.