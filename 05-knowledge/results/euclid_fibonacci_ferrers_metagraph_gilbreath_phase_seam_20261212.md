# The Fibonacci staircase is a recursive tournament matrix; its XOR seam has an exact phase footprint

This joins the [Zeckendorf–Ferrers tournament archive](https://github.com/eliottcassidy2000/math/blob/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb/05-knowledge/results/tournament_cube_zeckendorf_ferrers_packing_20261209.md), [literal Turing and Lonely Runner certificate machines](https://github.com/eliottcassidy2000/math/blob/7f6987db0cc31f79d603cfa58488a23d3e5c4b75/05-knowledge/results/session135_fractran_tm_structure_20261101/README.md), and the [additive Gilbreath strip archive](https://github.com/eliottcassidy2000/math/blob/acd10b369791be51c5a222f8dca97476005630b4/05-knowledge/results/collatz_oscillation_gilbreath_20260926.md). It treats the uploaded [89-row Zeckendorf picture](https://commons.wikimedia.org/wiki/File%3AZeckendorf_representations_89px.svg) as an actual recursive layout.

## The Ferrers split is two marked subtournaments and a binary matrix

Let D_N={(r,c):0≤c<r<N}. Fix the spine 0→1→⋯→N. Cell (r,c) is the chord joining c and r+1, with bit 1 for c→r+1. These are exactly the non-spine edges; any binary assignment gives a named tiling, and its bitwise complement gives the other end of the fixed-spine metagraph line. This statement concerns named presentations, not their unlabelled quotients.

For N=a+b, split D_N into D_a, a b-by-a rectangle, and a shifted D_b. The two smaller tournaments are on 0,…,a and a,…,N and share exactly the vertex a. The rectangle is precisely the cross orientations between 0,…,a−1 and a+1,…,N. Conversely those three pieces paste uniquely. In particular a square m×m binary matrix is an unrestricted set of orientations in a line on 2m+1 vertices, with both smaller tournaments held fixed. An arbitrary binary collection can also be assigned to distinct named chords and the remaining chords frozen; that alone does not transfer structural theorems or unlabelled symmetry.

When N=a+b is a sum of successive Fibonacci numbers, a row r≥a begins with the greedy summand a and the residual r−a<b. Thus the top-left staircase, large b-by-a block, and bottom-right staircase in the picture are literally those same pieces. At 89 the first step is 55+34; iterating the split draws the nested rectangles.

## A Zeckendorf constraint becomes a local directed-triangle gate

At right-hand vertex r+1, let b_i be its cross-chord bit at column i, and use the local logical digit x_i=b_i XOR (i mod 2). Between adjacent eligible left vertices i,i+1 the spine edge is fixed. The triple (i,i+1,r+1) is cyclic on the original board iff (b_i,b_(i+1))=(0,1), and on its chord complement iff it is (1,0). Hence forbidding a directed triangle on the complement for even i and on the original for odd i is exactly the constraint that two adjacent logical digits may not both equal 1.

This is a literal finite-state restriction on tournament presentations: one bit of running memory per row (the preceding digit) suffices, and both preceding-digit states are distinguishable by appending 1. Splitting the staircase at the rectangle keeps that boundary bit in each nonempty cut row. Number the Fibonacci numbers F₀=0,F₁=1. There are ∏_(r=1)^(N−1) F_(r+2) **marked** tilings satisfying every row's gate. For N≥2, forgetting which of the two complementary tilings was marked leaves precisely
```
∏_(r=1)^(N−1) F_(r+2) − 2^(N−2)
```
qualifying named-spine pairs: both sides qualify exactly when every nonempty logical row alternates, giving 2^(N−1) marked boards counted twice. This imposes the Zeckendorf language locally; it does not assert that every row must be the digits of its row number.

## What a Gilbreath/Turing seam forgets: exactly one relative phase per split row

On a strip whose values already lie in {0,2}, divide by 2. The absolute-difference update is the binary derivative D(x)_i=x_i XOR x_(i+1). For h≥1, D^h kills a global complement. Thus each half-tape read independently up to complement forgets its phase. At a join, the *relative* phase matters: complementing only the right half changes precisely those depth-h outputs straddling the cut whose number j of right-hand inputs satisfies
```
1 ≤ j ≤ h,   binom(h−1,j−1) is odd,
```
with only physically available windows retained. Proof: the h-th derivative has taps binom(h,i) mod 2; summing the j consecutive rightmost taps gives binom(h−1,j−1) mod 2 by Pascal's identity. Lucas's rule says j−1 must be a binary submask of h−1. When both halves have length at least h, exactly 2^popcount(h−1) cells change, uniformly over all tape contents. One relative bit is both necessary and sufficient. This is the phase at one fixed split, not the memory needed to process an unrestricted stream: the latter needs h bits after startup, because the h crossing outputs with a fixed right continuation read the h previous left bits by a triangular map with diagonal 1. The shift-register algorithm attains h.

For the 55+34 split, the 34 bottom rows have right-tail lengths 0,…,33. At depths 8 and 9 the left 55 columns are longer than h. Flipping the relative phase in all 33 nonempty right tails changes
```
Σ_j (34−j) [binom(h−1,j−1) odd]
```
cells across the cut: **236 at depth 8, but just 58 at depth 9**. At 8 the allowed j are 1,…,8; at 9 they are just 1 and 9. The row phases are independently readable at both depths because the j=1 window always detects the phase. A machine reading one row at a time need not hold all of them at once.

A comparison with the [Paley filtration transport](https://github.com/eliottcassidy2000/math/blob/3afb69639be16dded5097a527b74922312549114/05-knowledge/results/euler_filtration_transport_paley_to_cyclic_necklace_banks_20261212.md): a valuation-shell average preserves totals but can forget the particular shifts; the two half-tape quotients preserve each local derivative but forget the relative phase. Here the exact forgotten support follows the binary submask recursion. The older [Lonely Runner chord-grid masking example](https://github.com/eliottcassidy2000/math/blob/b22b19501381706f22413ee90b67125f8afaf526/05-knowledge/results/fermat_dihedral_tournaments_and_lonely_chord_grids_20261127/README.md) makes the same methodological distinction: an entire grid statistic can discard precisely the orientations a tournament retains. Neither example reduces Lonely Runner to this tournament family. Likewise the additive seam calculation applies only in the binary Gilbreath strip; it does not prove that prime differences enter one, or settle their left boundary.

Exact replay checked the triangle gate on all 32,766 nonempty binary words through length 14, and the phase support against direct XOR iteration at depths 1–128.
