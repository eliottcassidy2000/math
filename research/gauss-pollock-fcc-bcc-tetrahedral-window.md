# A tetrahedron plus an opposite pair fills a seven-octahedron window

**Theorem.** Put O(n)=(2n³+n)/3. For every dyadic a=2^k≥4 and positive c, every integer
`6O(a)+O(c)+4aQ,  a²/2 ≤ Q < a²,`
is a sum of seven positive octahedral numbers with the singleton c fixed. Repetitions are allowed. With the [sharp centered reflection chart](https://github.com/eliottcassidy2000/math/commit/b7c79c381c2ca7ff73307cf7ad861aac5e403cb3), this gives (335/324)a²+O(log a) distinct target integers at each fixed (a,c). This is exact window coverage, not a theorem about choosing (a,c) for an arbitrary target.

## Archive dictionary: the same three axes in two lattices

The archived [score shells and Voronoi cell](https://github.com/eliottcassidy2000/math/commit/17f79bf9aeaef2be2aee27de08e87edaadb23a7c) and [orderings as a permutohedron](https://github.com/eliottcassidy2000/math/commit/f22284c4100fe9f9a23169122e588acf11ce5143) meet at A₃. The four named offsets are
`(x+y+z, x−y−z, −x+y−z, −x−y+z)`.
Their sum is zero, their squared norm is 4(x²+y²+z²), and their cubic sum is 24xyz. The inverse sends an integral zero-sum vector u to ((u₁+u₂)/2,(u₁+u₃)/2,(u₁+u₄)/2). So the coordinate lattice is (1/2)D₃. Its dual up to scale is D₃*, the body-centered cubic lattice. In these coordinates the nearest D₃ directions (±1,±1,0) and permutations cut out the rhombic dodecahedron. On the dual side the square and hexagonal walls come from directions ±eᵢ and (±1/2,±1/2,±1/2); its Voronoi cell is the truncated octahedron, also the S₄ permutohedron up to similarity. The 24 ordering chambers permute the four offsets; they preserve the three-axis norm and the cubic term. This is an actual lattice/coordinate bridge, not an inference from equal vertex counts.

The [Berggren reconstruction from three signed child minors](https://github.com/eliottcassidy2000/math/commit/931df60c4fe7270cfada0154cbf5215ae621cab9) provides a useful comparison: a reversible coordinate read preserves the parent quantity but permits a better orientation. Here the exact analog of the Pythagorean norm read is the three-square certificate below. Its comparison signs are chosen before inversion, and its three permutations are then used to make the four indices positive.

## Tetrahedral shear and exact norm recovery

Use four indices a+uᵢ from the tuple above, two indices a±w, and c. Their sum under O is
`6O(a)+O(c)+4a[2(x²+y²+z²)+4xyz/a+w²]`.
At x=a/2 the bracket is a²/2+D where D=w²+2(y²+yz+z²). This replaces the square-axes form by an A₂ plane plus a line without spending an eighth term.

Define
`s=(w+2y+z, w−y+z, w−y−2z)`.
Then |s|²=3D. Conversely any integer triple of squared norm 3D has all coordinates zero mod 3 or all nonzero mod 3, by the square residues 0,1. Choose independent signs to make their residues equal. The inverse
`w=(s₁+s₂+s₃)/3, y=(s₁−s₂)/3, z=(s₂−s₃)/3`
is then integral. Thus D is represented exactly when 3D is a sum of three squares. By Legendre, the excluded D are exactly 4^e(8j+5). This also explains why the original chart's 7 is complementary to the new chart's 5: multiplication by 3 exchanges those two odd mod-8 classes.

## Positivity by the closest pair, and stitching the window

The three values y,z,−y−z have sum zero and squared norm D−w². Their permutations preserve the norm; name the closest pair y,z. If their smallest gap is d, the three pairwise squared gaps sum to at least 6d², and equal three times that squared norm. Thus |y−z|≤sqrt(D/2). Also |y+z|,|w|≤sqrt(D). When D<a²/2, the two low indices 3a/2−a ±(y−z) are positive, the two high indices 3a/2±(y+z) are positive, and so are a±w.

The centered three-pair chart handles Q<a² except 4^e(8j+7): its three radii are each at most sqrt(Q)<a. For an excluded Q in the stated window, e≤k−2 (since its smallest value at e=k−1 exceeds a²). Hence a²/2 is divisible by 8·4^e, and D=Q−a²/2 is itself 4^e times a number congruent to 7 mod 8. The A₂ chart therefore represents D exactly and positively. The window's lower endpoint works as well (D=0). The new witnesses add a²/12+O(log a) previously missing Q to the sharp reflection chart, using the same centered baseline and the same singleton. Adding the previous 77/81 count with Y=(a−1)² gives 335/324.

Example a=16, c=1, Q=135: D=7 uses (y,z,w)=(1,1,1); 25057=O(26)+O(22)+2O(8)+O(17)+O(15)+O(1).

The same construction works for all even a on that half-window for every centered-chart exception of depth e with 2e+3≤v₂(a²/2). Also, if c runs through a full system modulo 4a for dyadic a, the target lists are disjoint: 3(O(i)−O(j))/(i−j) is odd, so O is a permutation modulo 4a. The remaining problem is the selection of the center and singleton for arbitrary N. No distinct-index assertion is made.
