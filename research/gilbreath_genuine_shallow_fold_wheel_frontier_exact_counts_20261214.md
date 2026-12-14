# Genuine shallow fold marks have a finite-state wheel decoder

The [two-margin crossing hardness](https://github.com/eliottcassidy2000/math/blob/2a40f0e36bf957ee6f72239e9d76f138a162f806/research/gilbreath_fixed_chart_rounding_ideals_two_margin_hardness_20261214.md) and the [sparse three-mark disjoint hardness](https://github.com/eliottcassidy2000/math/blob/5eb0d664d0bdedae0b3be98d6389885eb9a1c414/research/ramanujan_gilbreath_sparse_positive_margin_hardness_disjoint.md) allow margins with arbitrary support. A large bank of marks that actually comes from a **bounded-depth fold** is different. Its comparisons have local contiguous cones, and can all be tested and counted simultaneously without listing global sign sheets. The algorithm takes positivity, the actual modulus offsets, and exact crossing lock bounds at face value. It does not turn wheel candidates into prime tuples.

## State and transition

Let d_0,…,d_(n−1) be reference positive half-gaps; edit each by at most k and keep it positive. Let z_j be cumulative edit through the first j gaps, z_0=0. Give each prefix an allowed set of residues modulo the numerical wheel W (e.g., the classes that avoid one shared omitted class at each small prime after converting the half-gap edit to the full label). Impose any fixed collection of inequalities L≤z_r−z_l≤U. They include exact spans and can cross. A left endpoint is **open** at layer j if l≤j<r for at least one such lock. Write w for the largest number of distinct open left endpoints.

The genuine fold checks may name arbitrary signs, ties, or allowed output heights at positions of depths ≤T: for a depth-h gate its two parent cones touch exactly a contiguous input window of h+1 gaps. The output is the absolute difference between the parents, with sign computed from right minus left, not chosen independently. At layer j keep:

1. the last min(j,T) edited gaps;
2. z_j, and the saved z_l for each open left endpoint l;
3. the number of histories giving this state (or a witness pointer instead).

Append one of at most 2k+1 integer gaps. Check the new label's wheel phase as a function of the new cumulative edit. Close every lock at this right endpoint by reading its saved left potential, and record any newly open left endpoint. Recompute just the right edge of the small suffix triangle to check all gates whose newest source is this appended gap. No past mark can reappear in a later cone except through the saved suffix: a depth-h gate uses at most h preceding inputs. Therefore equivalent states have identical legal continuations; their counts add, and any retained path can be replayed as an actual positive integer gap tape with its genuine folds.

The number of states per layer is at most (2k+1)^T(2nk+1)^(w+1) for one shared wheel class. All prefix potentials are bounded perturbations, not absolute labels; huge gaps or spans do not increase that count. At most W enumerations are needed if the common omitted wheel class is not prescribed. The sum over classes can overcount a word if it has more than one missed class, so for exact counts fix the class (as in the prime-anchored example) or carry the actual remaining omissions. For fixed radius, depth and open-endpoint width this is polynomial in the number of drivers. When all lock endpoints are individually anchored, their potentials are known, and the saved-potential factor for open starts disappears entirely. This is a bounded-radius result, not a symbolic first-radius algorithm independent of k.

Pseudocode for the replay: initialize one state with z=0 and an empty suffix. For every surviving state and driver in its box, perform the phase and closing-span checks, then run pairwise absolute subtraction on the saved suffix plus that driver once for each requested depth, testing the sign of its last signed subtraction and the absolute output. Drop expired potentials and old suffix entries. Merge by (current z, ordered open values, suffix), adding counts. Compare with direct enumeration of whole edit words using the same fixed wheel class.

## The archived 313–347 segment separates true gates from arbitrary quotas

Return to the actual consecutive primes (313,317,331,337,347) used in the [crossing exact-margin rail example](https://github.com/eliottcassidy2000/abstract-structures/blob/1ef39dd5054b26707d420ae1eb38e8f0c5729a48/abstract-concepts/gilbreath-overlap-unit-marked-rail-and-zero-cycle-torsion.md), but now ask for the **actual comparison signs**, not arbitrary signed quotas. Keep only the span of the two endpoints and use the anchored wheel 3·5·7, avoiding class 0 at each prime. The baseline half-gaps are (2,7,3,5).

| Half-gap radius | All wheel-admissible words | First-round signs fixed | First two rounds' signs fixed |
| ---: | ---: | ---: | ---: |
| 1 | 2 | 2 | 1 |
| 2 | 5 | 3 | 1 |
| 3 | 9 | 5 | 1 |
| 4 | 11 | 5 | 1 |

For example at radius one the only alternative is (3,6,3,5), whose altered label is 319=11·29. It has first-round signs (+,−,+), just like the prime word; its first second-round comparison is a tie where the actual prime word is strictly negative. Yet both depth-three apices are exactly 1. Thus the apex alone, even with the first genuine sign row, does not identify the true local sheet. Here neither modulo 11 nor primality was used in the decoder. The second-round sign rejects that alternate wheel word, not all synthetic words at arbitrary radius.

The DP matched complete enumeration on 2,400 finite instances with genuine signs/height bands, including 545 with crossing interval locks. The proof is the locality of absolute differences themselves. It identifies a tractable physical regime on the other side of the arbitrary-score reductions; it does not settle variable-depth optimization, prime realization, or any of the all-depth Gilbreath targets.
