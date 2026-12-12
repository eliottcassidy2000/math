# All binary voltage classes through twelve active directions escape

In the affine-polar 81-point book-cap-two cover model, a direction is active when the six-route XOR is nonzero somewhere along it. The [eight-direction classification](https://github.com/eliottcassidy2000/math/blob/951677b95881e7f8ab77b82740e4bfd45a2ba49b/05-knowledge/results/binary-gap-parity-minimum-eight-directions-escape.md) rules out a trap with eight active directions and shows that nine is impossible. This extends the exact escape test through twelve active directions. In particular **any binary trap must have at least thirteen active directions**.

```
active     supports   translation classes    gauge classes   least eligible gaps
  10          300              480                2,520             1,242
  11          360              360                3,240             1,845
  12         9,020          197,000           13,093,440            tested nonzero
```
A base gap is eligible if one return count in its double cover is 1 or 2. The last row asserts escape, not an exact minimum gap count. All 197,000 translation representatives in that row have an eligible gap among one common list of ten probes in the normalized chart. This ten-probe list need not work on an arbitrary unnormalized input without first translating it.

## Exhausting supports without an ansatz on voltage shape

Use the per-frequency F₄ rows of the [ten-direction parity bank](https://github.com/eliottcassidy2000/math/blob/cbb5be740a1aa7a81b14044d5c7277d7f4f5cccb/05-knowledge/results/littlewood_erdos600_binary_parity_ten_direction_bank_20261212.md). Projective words are normalized by their first nonzero coefficient. Retain every word of weight at most twelve. Distinct Fourier modes do not cancel as whole functions of base position. Thus the true directional support is the union of supports of the occupied words. Start with the single-mode supports and close under adjoining another union while the size is at most twelve. This over-generates candidates if the union would use two words at the same frequency, so the next pass requires exactly one word or zero per frequency and an exact final union.

For a candidate support S, collect every projective word supported in S, grouped by frequency. In each group choose zero or one projective word and one nonzero scalar in F₄. To quotient by translations, process chosen nonzero modes in the fixed frequency order. If the next frequency is independent of the earlier occupied frequencies, normalize its scalar to one. This is always possible: translation is multiplication by the character on each frequency, and a translation in the common annihilator of the earlier frequencies realizes all three scalar rotations on the new one. If it is dependent, all those remaining translations fix it, so its three coefficients must all be tried. At the end the common annihilator of the occupied frequencies is the stabilizer, and the number of binary voltage classes represented by the word is 3 raised to their span rank. This proves both completeness and absence of duplication in the weighted count.

## Actual return test

At each tested base gap, take the binary trace of the normalized frequencies to obtain the six route bits. The replay caches a six-bit mask per projective word, scalar and gap; adding voltage words XORs their masks. The popcount of the sum is the return count for offset one. With six routes in total this gives eligibility exactly when the count is nonzero modulo three, so the check is stronger than a parity read. For weights ten and eleven the replay checks all 2,430 base gaps per normal form to get the minimum counts in the table. For weight twelve the replay checks only the fixed ten normalized probes; every normal form has a nonzero eligibility witness. An eligible gap supplies a full deck matching of N/81 edges at cap two, independent of translations and gauge. No unrestricted escape result is asserted.

[Standalone exact replay](https://github.com/eliottcassidy2000/math/blob/9fb54fa5f1feec8b9d39b8212c07b42050ddb30b/research/replays/erdos600-binary-parity-twelve-direction-frontier.js). The fixed probe order is a deterministic list encoded by the replay; no probabilistic claim is used.

The census includes examples with **trivial translation stabilizer**. For example, in the replay's zero-based encodings use the four normalized Fourier words (frequency, packed coefficient) = (4,13), (12,528), (30,260), (43,85), each with amplitude one. Their frequency vectors are independent, and their union of active directions is {5,9,13,27,31,36,38,39,46,47,50,52}. This test is therefore not a consequence of escape in any translation-fixed chart.

The ten normalized probes are the pairs (direction, starting vertex) (45,57), (46,14), (17,51), (33,58), (5,29), (36,15), (46,42), (38,34), (9,19), (12,20). No optimality of that probe count is claimed.
