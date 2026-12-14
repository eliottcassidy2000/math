# Exactly five extra slots repair the original Fermat phase bank for mixed faults

**Exact append-only result.** The original 31-slot bank determines the phase modulo 20,160 but cannot handle one permanently erased slot and one wrong reply simultaneously. Keeping all 31 original slots, the smallest raw-slot extension that tolerates these mixed faults adds **five slots**. The same extension tolerates up to three permanent erasures with no wrong answer. It does not claim that 36 is the optimal size if the original bank can be redesigned, or that all 36 reads are necessary adaptively.

Add these raw offsets:

| Prime | Additional slots |
|---:|---|
| 2521 | 9, 90, 1095 |
| 274177 | 63448, 214383 |

## Why the append-only lower bound splits

A binary bank works for one erasure plus one error exactly when its minimum Hamming distance is at least four. If a pair differs in at most three positions, erase one differing position if needed, and split the remaining disagreements between the two candidate phases; each can produce the same transcript under its allowed faults. This rules out adaptive recovery too. Conversely a distance-four bank loses at most one differing position to the erasure, leaving distance at least three and a unique nearest codeword after one wrong answer. Three erasures without a wrong answer are equivalent to the same distance-four requirement.

The [original bank](https://github.com/eliottcassidy2000/math/commit/9a622e315a5211d636b1107b7a64351f76156ce4) consists of local phase lengths 1,260 and 64, joined only when the residues mod four agree. If two local phases in the same mod-four class differ at exactly three original slots, they combine with a single fixed opposite coordinate to make a global distance-three pair. A query at the other prime cannot separate that pair. Thus each prime has an independent, necessary coverage obligation: separate all of its same-class distance-three pairs.

- **2521:** there are 122 such pairs. The replay scans every new raw offset and records the pairs it separates. There are 2,499 nonempty distinct masks. No two have union all 122 pairs (nor can one, since the largest mask has size 81). At least **three** extra slots at this prime are necessary.
- **274177:** there are 64 such pairs. The replay scans every new raw offset. Any slot separates at most 49 of the 64, so at least **two** are necessary here.

The sum of the independent requirements gives five. Deduplicating coverage masks is valid for this lower bound: two offsets with identical masks cannot cover any pair that was not covered by one of them.

## Verify the mixed-class pairs too

Local coverage alone need not suffice, because both coordinates of a global phase can change across classes. The five listed slots do work: at *each* prime the 4×4 table of minimum local Hamming distances between mod-four classes has diagonal entries **4** (distinct labels within a class) and all off-diagonal entries **2**. If two global phases have the same class, at least one local coordinate differs and contributes four. If the classes differ, both local coordinates differ across those classes and contribute at least two apiece. Thus the total distance is exactly four, since an attained local diagonal pair can use the same opposite coordinate.

[Exact raw-slot scan and both distance tables](https://github.com/eliottcassidy2000/math/blob/25981eb383b243531ba599d93210172522eec44e/04-computation/fermat_phase_five_slot_mixed_fault_extension_20261214.cjs). Compare the [17-read theorem for two permanent erasures on the unchanged bank](https://github.com/eliottcassidy2000/math/blob/cc228bd330181d73eed5302a630faec87c74cc29/research/fermat_phase_permanent_erasure_seventeen_20261214.md). Both results are phase decoders, not primality tests.
