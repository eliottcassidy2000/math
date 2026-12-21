# The last four units of slack at the row155 no-reread ceiling

Here is a marked-cut version of [Weil's 56-block ceiling](https://github.com/eliottcassidy2000/math/blob/785a89b5639578f3c3b94db4f4fc370a5ae8b612/research/weil-gilbreath-row155-distinct-uniform-four-pair-capacity.md). It gives an exact inventory constraint at distance 2,240, not just a maximum number of blocks. Words and coordinate masks use the [same 20-word frame](./nemenyi-gilbreath-row155-684-distinct-reads-walsh-trade.md).

Let A={2,3,4,5}, the even circuit, and B={0,6,8,10,13,14,18,19}, the union of the two marked triples and their two anchors. For a balanced cut let w be the number of separated pairs in A x B minus 16. If A splits 2|2 then w=0. Otherwise orient the cut so A=0 and write t for the number of B vertices with bit 1. Then w=4t−16. The source four named dependencies imply exactly the following relations: in B, anchors x,y and triple sizes l,r obey l=x mod 2, r=y mod 2. Outside A and B, the two linked bits have total b=x+y mod 2 and the six remaining bits are free. A cut has total weight 10. Therefore for fixed x,y its t-histogram is
```
sum over l+r+x+y=t, l=x (mod 2), r=y (mod 2), b=x+y (mod 2)
    choose(3,l) choose(3,r) choose(2,b) choose(6,10-t-b).
```
Binomial coefficients outside their range are zero. The resulting nonzero rows (columns t=2,4,6,8) are
```
00 : 6 144   0  0
01 : 0 120 120  0
10 : 0 120 120  0
11 : 0 144 180 16
```
Every counted cut represents exactly one normalized physical linear mask, since complement is allowed by the even dependencies and cuts normalized at word 0 are the 15-dimensional image of the evaluation map. This proves the scarce inventory by binomial counting instead of linear programming: there are 6 cuts of weight −8, 420 of weight 8, and 16 of weight 16; the rest contribute zero.

In an exactly uniform distance-d bank each cut separates 100 pairs, so the bank length is 19d/10. The sum of w over the bank is 32d−16(19d/10)=8d/5. With distinct masks the total positive supply is 8·420+16·16=3616. Thus d<=2260 and the four-space modulus 40 gives d<=2240.

More precisely, let u_8,u_16 count omitted cuts of the two positive types and v_8 count included cuts of weight −8. Then the exact budget is
```
u_8 + 2u_16 + v_8 = 452 - d/5.
```
At d=2240 this is only **four**: any candidate bank is forced to take at least 432 of the 436 favorable cuts and at least 14 of the 16 double-weight cuts. This restriction does not assume invariance under any word permutation and does not require the bank to factor into 76-read blocks. It provides a small exceptional-cut search before solving for the neutral columns.

## Independent two-seed switch certificate (not the best known lower bound)

The [nine-copy seed](https://github.com/eliottcassidy2000/math/blob/9364a059f987b802a3fb18b494050037f3b48286/research/nemenyi-gilbreath-row155-684-distinct-reads-walsh-trade.md) has two rare nine-element cut orbits. Remove its consumption of both orbits by two more orthogonal four-column trades:
```
2993 9591 17454 27368 -> 25710 11249 19112 1335
11864 12446 25031 32513 -> 29063 15896 28481 8414
```
Apply the following three vertex permutations to the resulting seed, normalizing each cut at word 0; permutations are given by images in index order:
```
8 1 5 3 2 4 13 7 0 9 19 12 11 6 18 17 16 15 10 14
0 11 5 2 3 4 18 7 8 9 10 16 1 13 14 17 12 15 6 19
8 17 3 5 4 2 13 9 0 7 6 1 16 19 18 11 12 15 14 10
```
These blocks are disjoint from all nine original blocks and from one another. The direct evaluation replay from the nine-block note extends by applying these permutations to the new seed, then checking all 912 mask identities, their balances, and every pair distance in each block. This independent two-profile construction reaches distance 480; [Shannon's 19-block packing](https://github.com/eliottcassidy2000/math/blob/df609c0cf4a65824c033b55471665274fa27f977/research/shannon-gilbreath-row155-19-disjoint-blocks-exact-puncture-banks.md) is stronger. Neither claim addresses infinite prime renewal.
