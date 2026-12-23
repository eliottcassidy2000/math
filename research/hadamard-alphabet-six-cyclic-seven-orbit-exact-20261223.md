# Pass194 — exact cyclic seven-coordinate subfamily at alphabet six
Roots: cyclic-triple-deck-to-anchored-cut-clock, catalan-composite-modulus-unbounded-signed-classes, cyclic-lattice-cusp-prime-power-insensitivity. Pure mathematics.

Among six-symbol length-seven codes with pairwise exactly one agreement, and invariant under cyclic coordinate shifts with all words nonconstant, the maximum size is exactly 14. Every orbit has 7 words, so it suffices to show no three pairwise compatible orbits.

A word's autocorrelation must be 1 at each nonzero shift. This makes the histogram squared norm 13, count total 7; either one triple and four singles or three pairs and one singleton. Normalize symbol labels by first occurrence; quotient further by affine coordinate permutations i→a i+b on Z7, which preserve orbit compatibility. Exact enumeration of normalized partitions gives the following three first-orbit representatives and all cyclic-normalized compatible second-orbit representatives:
0010234: 1314322, 1241332, 1242133
0012132: 0344241, 0355251, 0234414, 0235515
0012321: 0344142, 0355152, 0241443, 0251553
In each row no two listed candidates are mutually compatible. Thus two orbits attain 14 and three are impossible. Direct check: for any two strings a,b define C_t=Σ_i 1[a_i=b_(i+t mod7)]; compatibility means C_t=1 for every t. Replay the first representative enumeration by recursively appending labels from 0..min(5,1+current maximum), keeping only words with all six nonzero autocorrelations 1, then taking lexicographic minimum over normalized affine images. Replay candidates by looping integers 0..6^7-1 converted to seven base-six digits, requiring nonzero autocorrelations 1 and compatibility with representative, then keeping lexicographically least cyclic rotation. Pair checking uses the same seven counts. Verified all three lists and all candidate pairs.

The exact optimum 14 is only for nonconstant full cyclic-orbit codes; a constant orbit can contribute one extra word and is not included. It is far below the unrestricted upper 27 of pass193, exposing how severely an attractive seven-clock symmetry can constrain the actual construction. The three representatives are a literal classification, not all partition shapes in unrestricted codes. Connects the prime-ending directional loop to tournament deck recursion: losing the phase of the word is safe only when the orbit compatibility is preserved.

**Full cyclic-invariant optimum is 15.** At most one constant word can be present (two distinct constants agree nowhere). The strings 0010234 and 1314322 each contain symbol 4 once and are compatible, so adjoining 4444444 to their two orbits realizes 15. This closes the constant exception as well.
