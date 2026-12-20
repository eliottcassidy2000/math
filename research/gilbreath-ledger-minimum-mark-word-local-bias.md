# The killed-minimum word is biased toward adjacent inversions

[Gauss's sharp diameter proof](https://github.com/eliottcassidy2000/math/blob/05ad3da500debd6afc1a8a9e16cdd1b5a36b4b8e/research/gauss-permutation-ledger-sharp-diameter-all-orders.md) marks a bridge by the larger of the two block minima it joins. Under the uniform [ordered Cayley ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/8aca8a70affbc44fff1430e665f378c3ad02c4c6/abstract-concepts/permutation-fence-ledger-vertices-ordered-cayley.md), that mark word is not uniform. Its fiber size is monotone along every inversion-increasing adjacent swap. There is also an exact local ratio after fixing the exterior, not merely an injection.

## Condition on everything outside a two-step window

Fix the ordered bridges before and after two consecutive slots and the named partitions immediately before and after the window. In a two-step merger, either two disjoint pairs of blocks merge, or three original blocks merge into one.

In the disjoint case both orders have the same number of fillings. In the triple case write the original block minima as A<B<C and their sizes as a,b,c respectively. The two marks within the slots are B,C, in either order. In increasing order, the first edge must join A to B: there are ab options, then (a+b)c. In decreasing order the first edge can join A to C or B to C, and the second joins the remaining block. Therefore the two filling counts and the ratio are
```
increasing = abc(a+b)
decreasing = abc(a+b+2c)
ratio      = 1+2c/(a+b).
```
Every such filling remains a valid full ledger because the named exterior and final partition are unchanged. Conditional on the triple exterior, the bias is toward decreasing order, with probability `1/2+c/[2(a+b+c)]`. The exact excess counts the fillings that cannot be gotten by simply reversing the two physical bridges of an increasing filling.

The physical-edge swap sends every increasing filling injectively to a decreasing one, preserving the named exterior. Summing these injections over all exteriors proves the monotonicity for whole-word fiber sizes. Consequently the increasing word has smallest fiber and the decreasing word has largest. The smallest fiber is exactly (n−1)!: for the increasing word the next singleton i must join the already assembled block of size i, with i choices of endpoint. This is a uniform ordered-ledger statement, not uniform sampling from all spanning trees of a permutation chart.

## The tetrahedron already needs the named word

With four labels the six fiber sizes are
```
word    123   132   213   231   312   321
count     6    10    12    20    16    32
```
These 96 ledgers are obtained by enumerating triples of physical edges, keeping those which merge distinct blocks at each step and reading the larger minimum. Thus the inversion count alone is insufficient: the two length-two inversion words give 20 and 16. The [Borel cut clock](https://github.com/eliottcassidy2000/math/blob/30ba34dd80df5a6c7a24f31bffc665d54abbcd70/research/gauss-permutation-extreme-ledger-borel-cut-clock.md) forgets orientation of the named minima, whereas this two-slot comparison keeps both the sizes and their order. No assertion about actual prime runs is involved.
