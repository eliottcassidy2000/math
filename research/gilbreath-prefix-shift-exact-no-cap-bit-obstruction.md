# The single-cap-bit Gilbreath certificate has a sharp no-read obstruction

The [pair-transport certificate](gilbreath-two-shore-pair-consistency-single-cap-bit.md) certifies all 8192 half-gaps' leading wall from cap 36, situated mod-8 chart through row 64, and the third half-gap cap <10. We now show **zero extra raw reads cannot suffice in this coarse tape model**, even with the full lower residue chart at all later depths and the exact binary reset row. This is an actual alternate bounded integer tape, not merely nonempty arc-consistency domains.

## 1. An explicit translated prefix
Let g be the actual 8192 half-gaps of consecutive odd primes starting from 3. Form g' by adding 8 to exactly the first **32** entries, leaving all later entries unchanged. Direct integer folding verifies:
* every g' is positive and ≤36;
* the entire situated mod-8 triangle through depth 64 agrees with that of g, including the left wall;
* row 64 is not just congruent but exactly equal (both binary, also independently guaranteed by the unanchored pair certificate);
* g'_0=9 whereas g_0=1, so the original leading wall starting from the initial prime difference 1 immediately becomes |18−1|=17 instead of 1.

Thus adding a lower chart at *any* later depth does not distinguish the two tapes; all rows below the binary reset are exactly equal. The obstruction is an early prefix gauge, not a late residue ambiguity. The modified tape is a positive even-gap tape from starting value 3, not a consecutive-prime tape (its first endpoint is 21), so this theorem does not obstruct using prime adjacency.

Combined with the previous successful one-bit certificate, the exact minimum number of extra raw Boolean reads in this coarse model is one (provided arbitrary single-coordinate cap predicates are allowed). The proof of necessity is the explicit pair of integer tapes; sufficiency is the monotone shared-witness elimination.

## 2. Local seam test for translation length
Adding a multiple of the chart modulus to a prefix changes no internal first-row differences. Its only initial change is the single boundary comparison. Thereafter only the backward cone of that seam needs to be recomputed; a literal shared sign comparison and lower-residue check at each touched gate is necessary and sufficient for preserving the complete lower chart. At depth R this costs O(R²), independent of prefix length (apart from checking input cap and positivity). This is the relay network's local perturbation transport in the actual absolute, not a frozen-sign, circuit.

Scanning prefix translations of +8 over lengths ≤32 shows length 32 is the first compatible prefix in this family. Additional compatible lengths ≤100 include 40,51,59,62,80,89. A +16 shift of the first 97 entries also gives the same chart and binary reset. It has first endpoint 37 (prime), which emphasizes that even a first-endpoint primality check is weaker than adjacency. We do not claim the full +16 translated tape is prime.

## 3. Which one-coordinate cap bits work in the shared-pair observer?
Use the unanchored fixed point of the pair-domain verifier, then pin each candidate value of each of the first 128 raw gaps and propagate monotonically from that same fixed point. This is equivalent to recomputing from scratch since domains only decrease, and it preserves the single marked coordinate. Exactly the following zero-based positions had a nonempty pinned closure that certifies every wall:
```
2,6,7,9,10,13,14,16,17,19,21,22.
```
In every case the only certifying pinned magnitude was the actual low representative (2,3, or 4). Every other pinned magnitude either leaves a wall bound >1 or is inconsistent. This is an exact finite classification **for this observer**, not of all possible anchored proofs. In particular none of these sites admits a less informative two-value cap inequality extending above the low representative, since the translated-prefix witness shifts all of them by +8 (or by +16) and gives a genuine bad tape rather than a merely unclosed domain problem.

There are also harmless compatible raw variations elsewhere: changing only index 79 from 1 to 9 preserves the entire lower chart and row64, and adding 8 to the seven-entry block at indices 33..39, originally (1,3,3,2,3,3,1), does as well. Both variations preserve the leading wall since their cones do not hit the early wall before reset. Thus the one-cap-bit certificate truly permits more than one full input tape; the distinction is not recovery of every magnitude, only a marked first-crossing condition.

## Replay outline
Generate the actual tape by a sieve through 120000, save rows 0..64 of absolute differences. For each changed interval, at step r update just the interval expanded one cell to the left (clipped to the valid row), taking untouched neighbors from the saved true row. Reject on any mod-8 discrepancy. Check positivity and cap on the modified top interval. For row64 compare the modified entries literally to the saved row. The remainder of that row is unchanged by construction; every later row is consequently equal.

This is the Recamán first-hit distinction in a concrete integer certificate: the early bad prefix and later harmless local perturbations have exactly the same large lower chart and reset, but the one named cap determines whether the origin's wall crosses its height budget. The arithmetic tensor's missing joint information is now represented by an actual finite translation mode and not just a formal null vector. The next useful prime problem is to force one suitable early cap from adjacency at a translated or growing boundary, where knowing the first few primes is no longer free.
