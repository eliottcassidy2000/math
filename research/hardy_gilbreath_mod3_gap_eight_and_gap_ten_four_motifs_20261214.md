# Modulo three cuts the gap-eight case to cap two

In the actual [Gilbreath conjecture](https://doi.org/10.1090/S0025-5718-1993-1182247-7), start with consecutive primes including 2 and repeatedly take absolute differences. Put a=(1,1,2,…) for the **halved** gaps of the odd-prime tape starting at 3. The statement for a finite prime prefix is equivalent to saying the leftmost entry of every iterated row of a belongs to {0,1}. Indeed the full difference tape starts with 1 followed by twice a, and |1−2u|=1 exactly for u∈{0,1}. The converse follows row by row up to the first failure.

Here is a bounded result using actual prime-residue structure rather than just the alphabet:

- Any odd-prime prefix starting 3,5,7,11 whose gaps are all at most 8 passes Gilbreath through that prefix. The same holds for any increasing odd tape with that start, gaps at most 8, and no later multiple of 3.
- At gap bound 10, the second difference of the halved-gap tape is bounded by 3. A height 3 occurs **exactly** on the four oriented triples (2,1,5), (4,5,1), (1,5,4), (5,1,2). Every violation in this bounded model requires at least one of these triples in its ancestry. Forbidding all four therefore suffices; forbidding just the other three never suffices, even when every later tape value avoids multiples of 3.

These assertions are for a bounded tape. They do not bound the gaps between the actual primes or prove the conjecture.

## Derivation

After 3 all residues of odd primes modulo 3 are nonzero. Therefore two consecutive halved gaps with the **same nonzero residue modulo 3** are forbidden, except for the first pair of gaps 1,1 that starts at 3. Among 1,…,4 the only potential difference greater than 2 is 1↔4, ruled out by this residue test. The first difference row has cap 2 and starts 0,1. The [published top-cap shielding lemma](https://github.com/eliottcassidy2000/math/blob/e9ebbe64cc6e27f7b91f08e998b179d37936bcac/research/gilbreath_arbitrary_cap_maximum_runs_truncated_mergers_20261214.md) rules out a cap-2 apex for any ancestor interval containing an intermediate 1. Every left interval after the first nontrivial step has such a 1.

Among 1,…,5 the same test forbids both difference-3 neighbor pairs 1↔4 and 2↔5, so row one uses only 0,1,2,4. A 4 comes from 1↔5 and cannot touch a 0, since repeating either 1 or 5 is forbidden. Thus row two is ≤3. Its value 3 must come from 4↔1 in row one, giving exactly the four oriented triples displayed above. Row two starts at 1. When a left ancestor cone on that row contains no 3, it lies in [0,2], so top-cap shielding again excludes 2 at its apex. Even when a 3 is present, shielding by the leftmost 1 excludes a final 3, so the bounded model can fail only by a normalized value 2 (a 4 on the unscaled second column).

## The four orientations cannot be dropped one at a time

In the order of the four triples as displayed in the statement, the following normalized tapes avoid the other three triples, respect the modulo-three rule, and have apex 2:
```
1 1 2 1 5
1 1 2 4 5 1
1 1 2 3 1 5 4 3
1 1 2 1 3 5 4 3 5 1 2 1
```
The first is even an actual prime subsequence: 3,5,7,11,13,23. With 2 included, its final left entry is 3. It skips 17 and 19 and is therefore **not** a counterexample to Gilbreath. Rather it isolates the arithmetic that a larger palette must use: generic congruence admissibility, or primality of the selected sites by itself, cannot replace consecutiveness.

The [small deterministic replay](replay_hardy_gilbreath_mod3_gap_ten_four_motifs_20261214.js) exhausts the admissible two- and three-gap windows, and confirms each displayed word is a shortest first failure when only its named orientation may occur.

## Which of these contacts do the actual primes use?

All four occur among **consecutive** primes, so forbidding them globally is not an arithmetic route to the conjecture. Sieve and scan to 10⁶ gives:

| Normalized motif | First consecutive-prime occurrence | Count, last prime ≤10⁶ |
|---|---|---:|
| 215 | 277, 281, 283, 293 | 232 |
| 451 | 401, 409, 419, 421 | 230 |
| 154 | 1151, 1153, 1163, 1171 | 254 |
| 512 | 181, 191, 193, 197 | 244 |

All four entire prime prefixes still have leading ones (direct replay). The necessary next step is to distinguish an interior high motif from one whose influence survives to the edge. The four motifs form one exact two-mark square: reversal swaps whether the 4 is on the left or right of the first-difference pair; complementing the normalized gap alphabet by x↦6−x reverses the increasing/decreasing mark of that swing. Both transformations preserve the difference value and preserve the condition that successive prime residues may avoid zero mod 3 (with initial residue transformed appropriately). The two marks are geometrical; the actual prime sequence is not asserted symmetric.
