# Zero inner products determine the whole projective Gram matrix on the 144-site carrier

On the [72 antipodal lines of the Hurwitz cubature carrier](https://github.com/eliottcassidy2000/math/commit/309fa771545b1ecfe52ef5b2c6c1b16053e5789e), the unlabelled orthogonality graph preserves much more than the three shells: **every graph automorphism is induced by an orthogonal map**, modulo a global sign. There are exactly **576** such projective automorphisms. Thus the graph determines the entire matrix of squared normalized inner products on this fixed carrier, up to a global relabelling. It does not choose signs of representatives of antipodal lines or determine an arbitrary orthogonal realization outside this carrier.

The three shell labels A, B, C are intrinsic by graph degrees 13, 21, 10. In B the internal graph consists of three disjoint orthonormal frames (each K₄). Choose one frame and use its directions as orthonormal coordinates. For example, in the original coordinates take (e₁±e₂)/√2 and (e₃±e₄)/√2. In the new coordinates the line types are exactly the signed coordinate permutations of these representatives:
- A: (1,1,0,0);
- B: (1,0,0,0) and (1,1,1,1);
- C: (2,1,1,0).

This is direct: the original axis and four-sign short lines give the two-support lines, the original B lines in the chosen frame are axes and those outside it become four-sign lines. An original (1,1,1,0) transforms proportionally to (2,1,1,0); an original (3,1,1,1) to (4,2,2,0), which is the same projective type. Together they exhaust the 48 distinct signed-permutation lines of that type.

## Pointwise stabilizer of the marked frame

The zero-incidence profile of a line against the four coordinate axes already gives its support. On each support pair {i,j}, shell A consists of two lines with relative sign ±. A graph automorphism fixing the four axes therefore flips or retains the two labels on each of the six support pairs. Each B four-sign line is orthogonal to exactly one of the two A-lines on every such pair. The six choices are the products of a single four-sign vector, up to the common convention of replacing each product by its negative. In particular, applying the proposed swaps to the choice string of the all-plus B line shows that the six swaps must themselves have the form ε_ij=d_i d_j for four signs d_i. These are exactly the eight projective diagonal sign changes.

After undoing such a sign change, every A line is fixed and so is every B four-sign line by its six choices. A C line has one zero coordinate identifiable from the axes. Its unique A diagonal orthogonality among the three occupied coordinate pairs identifies the pair of unit-size entries and their relative sign; the third coordinate has magnitude two. The B four-sign lines orthogonal to the C line have the signs on the two unit entries arranged so both contributions are opposite to the double contribution. Comparing these orthogonal B lines determines the relative sign of the double entry, fixing C as well. Thus the pointwise stabilizer is exactly the eight diagonal sign changes.

Original coordinate permutations send the chosen B-frame to each of the other two (they permute the three partitions into complementary coordinate pairs). In the frame coordinates above, any permutation of the four axes preserves the displayed signed-permutation lists, so all 24 ordered frame identifications are realized for each image frame. Hence there are exactly 3·24·8=576 graph automorphisms, with the entire group accounted for by actual isometries.

## What is retained

If an unlabeled input is promised to be this carrier, choose any isomorphism from its zero-incidence graph to the canonical graph and assign the canonical squared inner products there. Two choices differ by the just-classified orthogonal automorphism and so assign identical squared angles to the corresponding input pairs. This is stronger than recovering shell labels or a cubature weight, yet it needs the same carrier premise. It is a separate analogue of the [unpaired-wall reconstruction for Mondrian](https://github.com/eliottcassidy2000/math/commit/0f5412a84b59a8db4ac757891e2dfbd267c5af68), not a reduction between a tiling and an angular configuration.
