# Row155 has fundamental period 40 and four exact residue classes

The [76-read uniform block](https://github.com/eliottcassidy2000/math/blob/093e4a558ae30041fb5c7ab8b9cc1a9090c1ae0b/research/gilbreath-row155-uniform-period-40-exact-76-physical-reads.md) gives eventual affine period 40 in minimum distance. It also gives the **fundamental** period 40 (20 in the number of lies) and the following exact values with no transient, for every q≥1:
```
distance        40q−3     40q−2     40q−1     40q
minimum reads   76q−4     76q−3     76q−1     76q
```
These are fixed-bank linear reads on the documented finite 20-word language; they are not constraints on actual infinite prime gaps.

## Puncturing the actual bank, not a fractional relaxation

Repeat q whole 76-mask blocks. The listed masks contain 11754, 17454, and 27076, with 11754 XOR 17454 = 27076. On a fixed pair difference the corresponding three bits therefore have even parity. Removing these three reads loses at most two units of distance on *every* word pair, yielding 76q−3 reads at distance 40q−2. Remove one additional read to get 76q−4 at distance 40q−3. Removing just one read from the original repeated bank gives the 40q−1 case. Every deletion uses existing individual physical masks, and repeated rows are allowed in the same model as the uniform block.

Each length is optimal by the [balanced-cut and odd-parity lower bounds](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md): for even distance use ceil(19d/10), for odd use ceil((19d+9)/10). There is a second removable parity triangle (12446,21221,25211), though this is not needed for the table.

## Why the eventual period cannot be smaller

For odd d put E(d)=f(d)−ceil((19d+9)/10), where f(d) is the optimal length. The [four-space obstruction](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-row155-all-lies-uniform-cut-period.md) gives E(d)≥1 when d≡9,19,29 mod40, while the one-read puncture gives E(d)=0 for every d≡39 mod40.

Any eventual affine period P on the odd distances has affine increment 19P/10 because the global asymptotic slope is 19/10. Its increment must be integral, forcing 10|P. Thus the lower-bound ceiling also changes by exactly that increment, and translating by P must eventually preserve E. If P is not divisible by 40, it sends the 39 class to one of the three forbidden residues, a contradiction. Hence every eventual affine period on odd distances is divisible by 40. Since the uniform block already proves 40 is an eventual affine period on all distances, this identifies the least period on odd distances and on all distances. For t lies write d=2t+1, giving least eventual increment 20 lies and 76 reads.

The [five-circuit column grammar](https://github.com/eliottcassidy2000/math/blob/8d5533c1e766c16aa4c079b907314ca8111f49f9/research/gilbreath-four-lie-five-circuit-column-grammar.md) describes relations among the rows. The puncture uses a different relation, among three *columns*, which bounds the loss on every pair simultaneously. Combining the column relation with the row restriction distinguishes the fundamental period from the existence of an appendable block.
