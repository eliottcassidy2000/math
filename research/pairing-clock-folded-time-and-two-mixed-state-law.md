# What remains of the pairing clock after a time fold?

Use the [exact nine-clock excursion law](https://github.com/eliottcassidy2000/math/blob/f03d960be8f102ba4824e4b5216936c41bc34be7/research/paley-nine-mixed-excursion-exact-partner-return.md). Here the null model has the same reported duration, but an independent uniform return permutation.

## 1. A one-bit clock is enough, and all moduli have an exact loss

Given duration ℓ≥1 the bias parameter is ρ_ℓ=(1/2)(−1/2)^(ℓ−1), and ℓ has geometric law (1/3)(2/3)^(ℓ−1). For any deterministic time report Z, the joint TV distance of (Z,return) from the null is exactly (2/3)Σ_z |Σ_(ℓ: Z(ℓ)=z) (1/6)(−1/3)^(ℓ−1)|. This follows by grouping the duration-weighted biases, since every conditional kernel is the same signed direction times its coefficient. The single named-pair read, with the report, still attains this distance. Full duration gives 1/6, and so does reporting only duration parity. A report attains 1/6 iff no nonempty report cell mixes parities. Dropping the report yields 1/12.

For Z=ℓ mod M, sum the geometric series in each residue cell. The exact TV is
```
(1/6) (1−3^(−M)) / |1−(−1/3)^M|.
```
So folding by ±100 does not cost any detection power (it preserves parity), even though duration-specific amplitudes can differ by 2^100. Folding by 19 or 163 does cost power, but by precisely 1/[3(3^M+1)] in either odd case M. The sign of the optimal test changes with report parity for the representatives 1 through M; for odd M this is not the same as knowing the true duration parity.

One way to generate this signed genealogy is a marked 2×2 rectangle in the 3×3 rook array: give its corners checkerboard signs and all other cells zero. The unnormalized mixed-step walk grows the total number of continuations by 4 and multiplies this rectangle contrast by −2. For each cell the contrast sums on its row and its column to zero, so its rook-neighbor weighted sum is −2 times its own weight. Keeping the two paired axes in this branching rule is the transferable idea; this is not a claimed identity for the usual toothpick sequence.

## 2. At four pairs one named partner stops being optimal

Take a matching of two shores of size m≥3, with all edges initially crossing the shores (clean). A switch selects any two matching edges and one of the two alternative re-pairings, uniformly. Condition on exactly two mixed states before next returning to clean. Relative to the initial clean matching the return is uniform within each of the following three conjugacy classes:
```
one transposition       : 1/2
one 3-cycle             : 4/(m+5)
two disjoint transposes : (m−3)/(2(m+5)).
```
All other cycle types have probability zero. Each return law has fair parity, but a named initial pair survives with probability 1−(3m+11)/[m(m+5)]. For every m≥4, this one-bit read is strictly weaker than the full TV test: identity (negative deviation) and a transposition avoiding the named pair (positive deviation, since 1/[2 binom(m,2)]>1/m!) both make the same read. The m=3 one-bit optimum is therefore exceptional. From m=6 on, all three supported classes have per-element mass at least 1/m!, so the exact total variation is 1−[binom(m,2)+2 binom(m,3)+3 binom(m,4)]/m!.

**Proof.** The first step selects two original pairs and makes one internal edge on each shore. The second step must preserve the number of internal edges on each shore at one: if it creates a second internal edge on each, one final step cannot restore clean. The two options for the second step are (i) switch two of the remaining cross edges, keeping them cross, in binom(m−2,2) ways; (ii) switch one cross edge and one internal edge in 4(m−2) ways. Each can return clean in two equally likely ways. For (i) those ways give one transposition or two disjoint transpositions; for (ii) they give one transposition or one 3-cycle. Relabeling gives uniformity within each class. The expected numbers moved are respectively 2,3,4, which gives the named survival rate. For m≥6 the per-element probability comparisons reduce to (m−3)!≥(m+5)/12 and (m−4)!≥(m+5)/[4(m−3)]; both hold at m=6 and strengthen thereafter. Exhaustive replay checked all 32,604 conditioned paths for m=3 through 12.

## 3. A separate Chan–Pak pair test: the smallest non-additive marked contact

The [four-vertex opposite-arc square](https://github.com/eliottcassidy2000/math/blob/d8aa18ad76d20b22d8352f9749183ed71e0f7f3b/research/rule90-two-source-overlap-tournament-flip-squares.md) can visit all four unrooted classes by choosing the two bits on opposite arcs. But total Hamiltonian-path count H loses one class distinction and is always additive on **every** opposite-arc square on four labels. Indeed in the mixed difference Δ_eΔ_f H only paths that traverse both marked edges survive. Collapse the two oriented edges to blocks. At order four there are just the two block orders. The first order contributes the cross matrix at (last of first block, first of second block); after applying both differences, the reversed block order contributes its negative, by tournament complementarity and reversal of both indices. Thus they cancel.

At order five one extra label is enough to break the cancellation. Orient i→j for i<j exactly on arcs 04 and 12 among the eight frozen arcs; all the other frozen arcs point down. On varying 01 and 23 (0 means down), H on (00,10,01,11) is (9,9,15,13). This has pair difference −2. For this fixed pair of marked arcs over all 256 frozen orientations the mixed-difference histogram on (−4,−2,0,2,4) is (10,56,124,56,10). All 48 opposite-arc squares on four labels were checked; 24 cover all classes, but none has nonzero pair difference. This complements the [toothpick extension grammar](https://github.com/eliottcassidy2000/math/blob/9fef90553e5c648af46adb87480d226adc2f9b4b/05-knowledge/results/toothpick_grammar_creators_20261116/GRAMMAR.md): retain a two-contact contrast when growing the marked branching tree, rather than expecting one-contact increments to suffice. This is separate from the [Chan–Pak prime addresses below 100](https://github.com/eliottcassidy2000/math/blob/e4d42b60853a410cc9c4f3b4070880ff088c158c/05-knowledge/results/ramanujan_chanpak_all_primes_below_100_joint_lifts_20261211.md); it does not improve their real height bounds or prove completeness.

## 4. The two Ramanujan comparisons are tests, not identifications

For the classical class-number-one discriminants −19, −163 let J=−j((1+i√d)/2), so J is respectively 96³ or 640320³. The [singular-modulus expansion](https://www.degruyterbrill.com/document/doi/10.1515/crll.1985.355.191/html) at q=−exp(−π√d) gives exp(π√d)=J+744−196884 exp(−π√d)+O(exp(−2π√d)). Accordingly the approximation log(J+744)/√d to π has leading positive error 196884/[√d (J+744)²]. This is a different exponentially small correction from the odd-clock loss: that loss has base 3 and no modular form has been identified. The modular −1/12 has another source: q(d/dq)log(η^(−2))=−E₂/12 by the eta product and its initial power q^(−1/12). The unmarked signed clock bias can be −1/12 if expressed as uniform minus named survival, but that equality of numbers does not identify the mechanisms. See the [archived Ramanujan CM visibility test](https://github.com/eliottcassidy2000/math/blob/c42f14f379eef85a28a30b89f17155387429c78d/05-knowledge/results/ramanujan_heegner7_trivial_cycle_20261006.md).
