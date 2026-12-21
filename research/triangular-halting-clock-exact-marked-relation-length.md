# The two-generator triangular clock has exact first relation length m+6

In the [two-generator virtually abelian halting clock](https://github.com/eliottcassidy2000/math/blob/f5d155cac464177d7feb5c3f7b6c3d5770d41ba8/research/halting-two-generator-virtually-abelian-padding.md), let t,r be the translation and reflection in D∞, ζ have order three, and τ be unit translation in the triangular lattice. The marked generators are a=(t,τ), b=(r,ζ). Compare the nonhalting group with the marked quotient by (t^m,1) for *any* m≥1 (the halting branch uses an odd prime m). The shortest word whose status as an identity differs has length precisely m+6. Thus this padding gives an additive constant, not just the previous multiplicative-constant comparison bound.

## Lower bound

A new relation has trivial triangular component and nonhalting dihedral value t^d, with d a nonzero multiple of m. Traverse the word from left to right and mark the accumulated signed exponent j of b. Each a-letter of sign ε contributes εζ^j in the triangular lattice and ε(−1)^j to d. Reading the common a-letters on two clocks, mod 3 for the complex directions and mod 2 for signs, is essential. The total signed b exponent is a multiple of six, since it must be zero mod 3 and mod 2.

Let A_i be the signed a-count at j≡i mod 3. Equality A_0+A_1ζ+A_2ζ²=0 is equivalent to A_0=A_1=A_2=v. At least |d|≥m a-letters are needed. If there are at least six b-letters we are done. Otherwise the count is even and the b-walk on Z returns to zero. With at most four steps its visited range has width at most two, so within each visited residue mod 3 the sign (−1)^j is constant. With at most two steps some residue is absent, v=0 and d=0. With four, either d=0 for the same reason or all three visited levels are consecutive; their signs sum to ±1, hence |d|=|v| and at least 3|d| a-letters are needed. The bound 3m+4≥m+6 finishes.

## Witnesses on the same two letters

- m=1: a b a b a b^(-2).
- m=2k: a^k b³ a^(-k) b³.
- m=2k+3: a^(k+1) b² a b a^(-k) b a b².

The displayed words have length m+6 and evaluate to (t^m,1). In the last word, at levels 0 and 3 the signed counts differ by 1 while the dihedral signs differ, so one balanced pair buys two units of translation. The unaffected two residue levels contribute 1 each to the common triangular count. This is a concrete Ferrers carry between two coprime seams, not just an appearance of the number six.

Adding the displayed word to any fixed presentation of the nonhalting group on a,b gives exactly the halting quotient. Conversely any presentation of that quotient on a,b must include at least one relation not valid in the nonhalting group: otherwise its kernel in the two-generator free group is contained in the nonhalting kernel. For all m+6 at least the longest length in one fixed base presentation, the minimum possible longest relator on the supplied names is therefore **exactly m+6**. The same first distinguishing length holds for two distinct finite periods m<n by using the witness for m. This strengthens the marked word and presentation cost in this variant; it does not settle abstract repetition for pure finite-table Aut towers.

Crosslinks: [Euler's optimal two-generator variant](https://github.com/eliottcassidy2000/math/blob/24b5d84a1d8c02671de1d5b7c88b3e3ead55eea3/research/euler-two-generator-clock-marked-presentation-cost.md); [marked atlas A06 and C06](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md). The two rails are the same-input CRT mark, the parities resemble the tournament reversible-register distinction, and the six-step wrap constrains minimum cost separately from the closing equality.
