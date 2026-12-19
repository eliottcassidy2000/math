# Truth-table rigidity does not retain a marked Collatz basin

The [linked Lean development](https://github.com/bjoernkjoshanssen/tt-auto/blob/main/TT_RIGIDITY.md) reports that every order automorphism of the truth-table degrees is the identity. Its useful proof pattern is a *marked* comparison: mask independent columns, get countably many candidate representatives, then use translated generic lists and meets to recover one named label while keeping the comparison list fixed. This is not a proof of stabilization of an arbitrary sequence of groups. We use the stated theorem and its proof outline here; this note does not report a fresh Lean build.

## The direct quotient forgets even the number of positive basins

For odd b put
```
F_b(n) = n/2           if n is even,
         (n+b)/2       if n is odd.
```
On Z₂, each has inverse branches y↦2y and y↦2y−b. Write Q_b(x) for the forward parity tape, in low-to-high binary order. The first r parities depend only on x mod 2^r. Conversely an r-bit word and arbitrary final y give exactly one branch composition x=2^r y−c_w with integer c_w depending on the word: recursing backward, its two branch formulas have the required distinct parities. Thus the word specifies a unique residue mod 2^r, and every compatible infinite parity tape represents one 2-adic integer. This makes Q_b a computable, prefix-preserving bijection in both directions and conjugates F_b to deletion of the first bit. This is a simple instance of the [Bernstein–Lagarias conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). The real Collatz shortcut has the same prefix argument, with odd inverse y↦(2y−1)/3 in Z₂ and division by the 2-adic unit 3.

Each map just described, including the parity conjugacies, induces **identity** on truth-table degrees. A specified output bit is computed by a fixed finite prefix query. Deletion of the first bit preserves the degree: the missing bit is a single constant, allowed to be hardwired in the reduction for each input. This is not uniform recovery of the missing bit from the tail; the two preimages really differ. The identity on degrees here follows directly, without appealing to the full rigidity theorem.

But on the marked positive integers:
- F₁ has just one positive basin, the fixed point 1; everything else strictly descends.
- F₃ has exactly two positive basins, the fixed point 3 and the 1↔2 cycle; all n>3 strictly descend.
- **Each F₃ basin meets every residue cylinder in arbitrarily large positive integers.** For any specified prefix w of length r, choose y=2^m for the 1↔2 basin or y=3·2^m for the fixed-point basin, then take x=2^r y−c_w. For sufficiently large m this is positive, has the requested prefix, and lands at y after r steps. Since words biject with residues, this proves the density claim.

Consequently, even a computable 2-adic conjugacy that preserves the entire prefix tree, all cylinder sizes, all parity words and every truth-table degree can change the positive-integer basin count. This is a countermodel to a *method* that keeps only those data; it does not disprove any proposed equivalence using stronger marks.

## What a proof transfer would have to add

The finite-degrees shadow also identifies every positive integer, since each is computable; on the full 2-adic shift it identifies periodic computable tapes of arbitrary periods and aperiodic computable tapes. Any degree-only rank is constant along these orbits, so cannot be the strictly decreasing mark of a first descent certificate. In the group problem, unmarked recurrence of abstract types has an analogous information loss: a return isomorphism need not preserve the maps recording how one phase enters the next. The [prior marked-return calculation](https://github.com/eliottcassidy2000/math/blob/1f285c6f4644bd1228be78cf78ea5cb40f9a7b2d/research/hardy-collatz-automorphism-loop-marked-return-obstructions.md) already gives this distinction at D₈. It is a structural parallel, not a reduction.

The next useful target is a two-copy comparison that keeps the positive cone (and relative starting height) on the Collatz side and the actual canonical inner map on the tower side. As in the TT proof, require the common unmarked output to stay fixed while changing a single marked input; if the mark can change with output fixed, that proposed observer cannot certify descent. The explicit pair F₁,F₃ is a unit test for every proposed observer of this kind.
