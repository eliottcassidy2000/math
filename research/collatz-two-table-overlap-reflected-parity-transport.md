# Two signed Collatz table rails and what their overlap preserves

Use one square of coordinates for all tables. For n≥1 attach the table of modulus M=4n+1 to the + rail, and M=4n−1 to the − rail. Put a common point 0 at the table of modulus 1. The arrows carry their source table labels; the landing vertices need not be on the same square. On the + rail the unaccelerated cycle 1→4→2→1 uses the 5,17,9 source labels in this rail convention. If one instead labels those three arrows by the reflected-source modulus 4n−1, their labels are 3,15,7. This distinguishes a source-label convention from changing the arithmetic. For the − rail the source table sequence 3,7,11,15 gives exactly the arrows 1→2, 2→1, 3→8, 4→2.

At even n read half in the inverse-of-2 column of the table of modulus M. At odd n read the cell (3,n) and add the rail sign before taking the output (for n=1,3 and modulus 3 or 11, use row 3 reduced modulo the table modulus). The expression 3n±1 lies strictly below its own M, so this gives its actual nonnegative integer value; the intermediate residue and addition can be taken modulo M. The resulting graph has exactly one arrow from each vertex including 0. Its nonzero rails stay on their own sides.

## Exact overlap of the squares

At a fixed source address n, the two tables have common coordinate square 0≤i,j≤4n−2. Their canonical residues agree at (i,j) **if and only if ij<4n−1**. In fact M− and M+ are coprime (their difference is 2 and both are odd). If the residues agree at r, then ij−r is a multiple of (4n−1)(4n+1), but 0≤ij−r≤(4n−2)^2, strictly below that product. The common square is therefore glued exactly up to its first hyperbola ij=4n−1; beyond it the two table values are genuinely different. In particular (3,n) is a safe shared cell for n≥3, with the n=3 case also satisfying 9<11.

## The signed orbit overlap has an exact depth and scale

For this paragraph use shortcut steps T±(x)=x/2 on evens and (3x±1)/2 on odds. The − map is conjugate to the + map by sign reversal on the integers. Let x,y>0 and h=v₂(x+y). Then the + orbit of x and the − orbit of y have the same first h parity bits and disagree at the next bit. More precisely, for 0≤k≤h their k-th positions X_k,Y_k satisfy
```
X_k+Y_k = 3^(r_k)(x+y)/2^k,
```
where r_k counts their shared odd choices before step k. Before k=h this sum is even and therefore the two parities agree; at k=h it is odd. At a shared odd step the two constants cancel, and at a shared even step the sum simply halves. This is the marked comparison that survives overlap; keeping only the initial table names or only the odd-count budget would not record when the two clocks part.

In particular, for 0<x<2^h and y=2^h−x, the sum at step h is the exact odd integer 3^(r_h). If 3^(r_h)<2^h, at least one of the signed orbits is strictly below its own starting height at that step. This is an exact paired descent certificate; it does not single out the plus orbit. In fact the minus branch is already below its own starting height whenever there is at least one odd step and the homogeneous multiplier is ≤1, since its accumulated correction is strictly negative. A uniform theorem on the positive Collatz branch needs further control of the plus correction and of which parity words can persist.

Parity coding for the + rule classically goes back to the [Bernstein–Lagarias conjugacy map](https://websites.umich.edu/~lagarias/doc/bernstein.pdf). The calculation here glues the two signed charts over the unevaluated square and separately tracks the signed finite-depth sum.

## Each odd step retains a signed mark in the ternary endpoint

Fix a shortcut parity word of length h, with odd positions 0≤i_1<⋯<i_r<h. At each odd position independently allow sign ε_j∈{−1,+1}; even steps are unchanged. The full two-rail graph does not permit changing sign mid-orbit: the mixed signs are a comparison bank of affine compositions, not new Collatz arrows.

For any one assignment of signs there is exactly one seed residue class modulo 2^h realizing that parity word. This follows by induction: for a prefix of length k, adding 2^k to its seed preserves the earlier parities and changes the k-th image by the odd number 3^(number of earlier odds), toggling the next parity. The terminal height z satisfies
```
2^h z = 3^r x + Σ_j ε_j 2^i_j 3^(r−j).
```
As x runs over that seed class, the terminal heights fall in one residue class modulo 3^r. **All 2^r sign words give distinct terminal classes.** Indeed, reducing 2^h z modulo 3 determines ε_r because the two choices ±2^i_r are the two nonzero classes. Subtract that summand and divide by 3, then repeat. At each level one normalized ternary digit is forbidden and the other two encode the sign. In particular the fixed + and fixed − images for a common parity word with r>0 are disjoint even if arbitrary input seeds are allowed: the terminal value modulo 3 already reads the last sign once its position is named.

This strengthens the two-sheet overlap dictionary: the dyadic cylinder fixes *when* the odd moves occur, while the ternary endpoint recovers *which signed affine moves* those were. It does not force a finite parity prefix of a fixed positive seed to descend.
