# Period-256 Rule 30: 14,771 post-defect columns, exact in the ≥1,850-precursor band

The moving-edge period-256 lower bound is **14,771**. It is the exact cap among all precursors that remain at period at most 128 for at least **1,850** post-defect columns. This closes the two large pending continuations from the [14,551 lower-bound search](https://github.com/eliottcassidy2000/math/blob/c16c3a69485d8e3d951b6a1cad83c79a14be6e82/research/rule30-period256-14551-physical-lower-bound-and-forced-bit-code.md) and extends the [≥1,900 exact band](https://github.com/eliottcassidy2000/math/blob/bc4570b94ca3ab3c67f3b1d9e5bdde9f281b861c/research/rule30-period256-7285-band-optimum.md). There is no claim of an unrestricted 256 upper bound.

## Complete finite band

There are 6,950 128-terminal precursor orbits of length ≥1,850, including 3,984 in the added strip 1,850–1,899. Hold one representative of the forced doubling phase per precursor, and thereafter enumerate both physical choices. The total is **133,709,462** continuation nodes, with no remaining cap. The four longest-running continuation searches in the added strip finish as follows:
```
old precursor  exact total horizon    tail-tree nodes
1873               14771                52787917
1865               12550                15336403
1870                5232                 1914383
1879               12888                49129417
```
Every other added-strip search was exhausted within its original one-million node allowance. Their combined count plus the earlier band gives the displayed full count. [Executable replay](https://github.com/eliottcassidy2000/math/blob/6d7716ffcada76b2e48a34bef3bf3a17db44bfcf/research/rule30-period256-precursor-at-least-1850-census.js).

The best precursor is one orbit, length 1,873, followed by the forced doubling column and **12,897** further columns. Exactly two maximizing suffixes remain after fixing the first doubling bit to zero. [Physical seed](https://github.com/eliottcassidy2000/math/blob/625c20ec464451cc3f0bdebafae258a1a184dcdb/research/rule30-period256-14771-witness.txt): append either next bit, and direct Rule 30 row evolution gives first mismatches at depths 1,876 and 14,774 at ticks 128 and 256, respectively; tick 512 returns the entire recorded word. The fixed-centre Rule 30 problem is separate.

## A short enumerative certificate for the same witness

Euler's [660-bit lookahead code](https://github.com/eliottcassidy2000/math/blob/0dea67d947fe7dbf15868d92cfae99e34df5c591/research/rule30-period256-14551-sixty-four-lookahead-code.md) is a much faster style of decoder for the earlier witness. If greater decoding time is permitted, an exact tail rank replaces the large tail bitstream. Under Shannon’s depth-first 128 phase quotient (visit zero child first and skip the redundant doubling child), there are **91** terminal prefixes of length 1,873. The maximizing precursor above is their zero-based rank **11**. Thus with the precursor length given, seven bits specify the precursor, and one more bit selects which of the two maximal continuations to take after canonical doubling. A decoder can enumerate the 91 prefixes, select rank 11, solve the fixed-precursor maximum and select a rank in its two tied suffixes (lexicographic order is enough for deterministic rank). The eight bits are an upper bound on the active payload *in this declared computation model*, not a universal description lower bound and not the speed of the finite lookahead code. Arbitrary rotations within the prescribed input phase need a separate rotation mark.

The shorter precursor range below 1,850 is still unclassified. The band already shows why local versions of “maximize the previous plateau” systematically miss the longer branch.
