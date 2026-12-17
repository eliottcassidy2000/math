# All-depth terminal image and uniform fibers of the 24-tile contact chart

[Shannon's bit-11 census](https://github.com/eliottcassidy2000/math/blob/b2525b06ecd7ef19648984f3668d4447fe7b767a/research/mondrian-24-free-terminal-complete-eleventh-bit-census.md) establishes the unique valuation word among assignments with four odd widths and six odd half-heights, as well as the exact terminal image and fiber size at modulus 2048. Keep the same labelled coordinate graphs and fixed area A=4435200 in width by half-height units. This note removes the depth restriction from the **terminal image and equicardinality**, not from the count of all assignments.

**Theorem.** For every k≥11 the exact image modulo 2^k of the released terminal map is
```
v₂(W)=8,   WH=24A mod 2^k.
```
It has exactly 2^(k−1) pairs. All terminal pairs have equally many coordinate assignments. In particular they are still 2^83 per pair at k=11, by Shannon's census; this does not assert how the internal count grows at larger k.

**Proof.** Reduction modulo 2048 preserves the odd counts and the valuations on every edge (each of two valuations sums to eight with the other). Thus the valuation word is Shannon's unique word at every depth. Tile labels 1,2,3 form the whole three-edge width path between terminals, each width exactly valuation eight; their sum has that valuation. On the dual half-height graph these three tiles are precisely all the edges out of the source; each has odd half-height. Flow summation by parts gives WH=24A in any coefficient ring. Equivalently each face-potential difference times a width difference sums as the total width times total complementary flow through the exterior edge.

Consider the following invertible operations on the coordinate assignments over Z/2^k, fixing both source potentials at zero:

1. Multiply all width potentials by any unit u and all half-height potentials by u^(-1). This changes (W,H) to (uW,u^(-1)H) and preserves every area exactly.
2. Add any δ divisible by 2^(k−8) to every non-source half-height potential. This changes only the three source-incident edges, each with width of valuation eight. Thus every product still equals A modulo 2^k, and the three odd half-heights stay odd. The terminal pair changes to (W,H+δ).

Take the published layout (W,H)=(16128,6600). The first operation attains every residue W of valuation eight because W/256=63 initially, and unit reduction is surjective. At fixed W the product equation fixes H modulo 2^(k−8), so the second operation attains every allowed H. More generally the two operations give a bijection between the whole fibers of any two allowed pairs. There are 2^(k−9) choices of W and 2^8 choices of H once W is fixed. This proves the claims. ∎

At k=11 the product equation reduces to H≡0 mod 8. At k=12 it gives H≡8 mod 16 for every W; at k≥13 the two odd parts are correlated by (W/256)(H/8)≡3(A/256) mod 2^(k−11). The local freedom is a source-cut translation, not an assertion of positive integral realizability for those modular terminal pairs.

Archive transfers: [finite entropy Pythagoras](https://github.com/eliottcassidy2000/math/blob/8b718b947c8e1621bec0de0dd96534289eea1c44/research/mondrian-finite-entropy-pythagoras.md) supplies the same flow summation by parts, [erasure seam cycles](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erasure-seam-cycle-threshold.md) distinguish observable boundary motion from invisible kernel motion, and [two-axis common forests](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) show why a shared label bank should not be replaced by two separate counts.
