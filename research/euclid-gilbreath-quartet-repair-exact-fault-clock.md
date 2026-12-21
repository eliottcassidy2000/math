# Exact no-reread fault clock for the quartet repair at 11,116,333

[Parmenides's coarse right-edge audit](https://github.com/eliottcassidy2000/abstract-structures/blob/8ffde6fc83a10b3e18138e1be29041a2b3b0d483/concepts/marked-path-jet-comparison/gilbreath-million-coarse-right-edge-one-repair.md) found a unique 151-entry exception, at 11,116,333. The six independent ambiguity bits of the coarse edge are at old depths 0,2,4,6,138,139. Write a,b for the two late bits (0 for magnitude 4, 1 for 6), and w for the four early bits. The exact bad completion set is
```
{ (w,0,1): w in F_2^4 }.
```
This is a single **affine** side of the late square, not the six isolated bad completions in the [adjacent five-parity problem at 11,116,307](https://github.com/eliottcassidy2000/math/blob/bb272dc675201a54b81f38d938a85a49007f80fa/research/euclid-gilbreath-sharp-edge-exact-no-reread-fault-budget.md).

Indeed, starting at 13, the coarse choices leave the height at a singleton 0 after processing the old driver at depth 130. Drivers 131 through 137 yield height 1. The next two folds give |(3+2a)−(4+2b)|, which is 3 exactly when (a,b)=(0,1), and 1 otherwise. The fixed suffix from depths 140 through 149 sends 3 to 2 and 1 to 0. The actual late pair is (0,0).

**Every fault budget.** With distinct effective linear XOR queries of the six ambiguity bits, require D=2e+f+1 separations from every bad completion to tolerate e wrong and f flagged erased reports. The exact minimum is
```
1                   if D=1,
2D−2                if 2<=D<=32,
impossible          if D>32.
```
In particular, one wrong report needs four distinct XORs of these bits, and one wrong report plus one erasure needs six. The two one-bit certificates are b and a XOR b; the four-read certificate can append w_1 and w_1 XOR b. We count only queries of the ambiguous bands at the fixed width, not the alternative of a deeper driver that changes the test.

**General affine-set principle.** Measure bad words by their differences from the observed good word. If these differences form a coset u+W not containing zero in an n-dimensional binary space, let c=n−dim W and U=2^(c−1). Exactly U query masks annihilate W and take value 1 on u, so they separate every bad word. Any mask not annihilating W separates exactly half of them; every remaining mask separates none. Summing the separations over that affine set gives n_reads >= max(D,2D−U). To attain it, take any D universal masks while D<=U. Beyond U, take all universal masks and D−U disjoint complementary pairs: pair masks in each nonzero restriction to W by adding a fixed universal mask. Each pair separates every bad word once. There are precisely 2^(n−1)−U such disjoint pairs; no scheme can require D>2^(n−1), since the full mask census separates a fixed nonzero difference exactly 2^(n−1) times. For the late quartet c=2, U=2. The two old-depth marks therefore have a different fault law from the three-direction Walsh triangle of the adjacent edge.

This is an exact refinement of a finite coarse certificate. It takes the independent band model and the observed good completion as given, and asserts neither new raw-gap measurements nor Gilbreath renewal.
