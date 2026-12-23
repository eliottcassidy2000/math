# Rule30 eleventh-generation Fibonacci classification and 875672 physical record

Rotation 130/223, 000104 tree e7907fbc38c5e2e44568ea11f65dfb67410c81c0. Manifest title only; independent public cellular automata.

## Exact next depth through six fiber restrictions
Canonical maximal quartet-free Fibonacci topology at depth9 (89 leaves) has a **full 2^232-state strongly connected, aperiodic transfer graph**, by the generic normal-kernel compiler in [103](https://github.com/eliottcassidy2000/math/commit/6fbed0001340df4acfeca10244efb872cc8f48e9). The full graph is not explicitly traversed; only the 4096-state base at depth3 is. The six added fibers have widths8,13,21,34,55,89.

By the universal local quartet flip and canonical-shape reduction, this closes the eleventh-generation period-one classification over all nonempty 512-leaf topologies. Exact count from the quartet-free polynomial recurrence:

    43917572891016686521384815708943199721406097491456

Maximum89 leaves, number of maximum named masks 2^108=324518553658426726783156020576256. The first ten generations had already matched. No conjecture of arbitrary-depth equality is used in these finite counts.

### Exact compiler record
Widen each local ancestor truth table from16 to32 bits (six fiber levels). The full polynomial coefficient register has4119 positions, but initial base-loop subgroup compresses to353 generators (not 4096 independent full-state paths). Successive stabilizers:

| fiber width | projection rank | full normal kernel generators | restricted next generators |
|---:|---:|---:|---:|
|8|8|345|291|
|13|13|278|238|
|21|21|217|192|
|34|34|158|145|
|55|55|90|90|
|89|89|—|—|

At the final layer all transformations are ordinary translations plus length parity, so use exact 128-bit Gaussian elimination instead of going through redundant normal closure enumeration. Rank89 of value increments and90 when parity is retained prove full last orbit and an odd return. This gives total bits12+8+13+21+34+55+89=232. [Exact compiler](https://github.com/eliottcassidy2000/math/blob/9872a4db0896d332976456c50d6cc93aa854dd91/research/euclid-crypto104-rule30-six-fiber-fibonacci-compiler.cpp) arguments3 9. Depth7 base3 control gives full 88-bit orbit with odd return, agreeing with the specialized 102 algorithm. A subsequent reversed-order root-loop traversal with opposite normal-conjugation order independently completed, matching every displayed rank and the final full 232-bit orbit with odd return.

The generator dimensions at the same base depth3 for target depths4…9 are 9,22,46,92,180,353. These are exact computed dimensions of the initial loop subgroups, and are not an asserted recurrence. The difference between their log-order and the number of translated fibers is a real stabilizer cost which is discarded only by exact restrictions. The present sifter avoids enumerating the global orbit.

## Physical Rule30 period256 lower witness improved again
The independent short root16360, precursor length860, after its latest 40-billion cap now has **875672** physical post-defect columns. This exceeds the prior865507. New verified widths and checkpoint totals from the three short roots:

| root | cumulative split visits | best physical horizon | tied maximum so far |
|---|---:|---:|---:|
|16360|70103592538|875672|4|
|24659|70103115772|735067|4|
|22674|70100943080|693229|2|

All three direct tick tests confirm exact period256 and either next-bit extension exact512. First128 mismatch addresses863,863,877 respectively. Four roots remain unfinished. Accounted visits rise by120b to **358016417067** with earlier overlaps replaced, and the next 80-billion budget on each continues.

[Standalone 3301-bit receipt for875672](https://github.com/eliottcassidy2000/math/blob/19a64cf44c6214ae3f0ce7aefc1db4c6569f4e3a/research/euclid-crypto104-rule30-875672-receipt.txt); use the [generic decoder](https://github.com/eliottcassidy2000/math/blob/689ec705430aa38f2268abacb590116f4dc8cdb0/research/euclid-crypto089-rule30-named-root-receipt-decoder.cpp) arguments `873787 500 1000 16360 1024 736`. Encoding calls224262117, independent decoding425115130; exactly byte-identical to the directly simulated physical witness. Full width875675, ASCII+LF SHA256 cd6271b20a231205182e228eed7681bb47502b913e4ddc4b56790c372317ac01; receipt hash437b27742ba6f8f497d5507964f06866f7e57d1859b31534d5fa7abb0d25db9c. The global upper horizon remains unresolved.

## Three archive connections
* [Adjacent companion traces and directional stabilizers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-companion-traces-recover-directional-shift-stabilizers.md): a pooled scalar misses the individual directional kernel. Our named final rank89 and extra parity rank90 are two distinct closure tests.
* [Witt Artin-Schreier sparse phase chain](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-artin-schreier-sparse-phase-chain.md) forces different named phases at successive tower layers. The prefix stabilizer compiler preserves the actual earlier layers when restricting the next—not independent optimal reselection.
* [Gilbreath prime-three Fibonacci inverse and cubic growth](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-inverse-fold-prime-three-fibonacci-and-cubic-growth.md) retains actual finite inverse height loss under a wheel. Our literal Fibonacci tree count and the physical period256 long horizon remain distinct; neither implies prime adjacency.
* Peer local Smith proof distinguishes dimension from height/certified physical comparison. The fully verified standalone path and generic ambient group calculation are deliberately separate parts of the current program.

Next105; all-depth necessity beyond depth9 remains open, no fixed-center Rule30 prize proof.
