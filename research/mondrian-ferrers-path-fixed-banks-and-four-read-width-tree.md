# Ferrers path contact queries: every optimal fixed bank, and the four-read seam tree

In the [Mondrian contact atlas](https://github.com/eliottcassidy2000/math/blob/27240133a6600790e8d06e10fd77875122d0194b/research/mondrian-24-ferrers-contact-atlas-and-binary-read-budgets.md), a generic width chart is a monotone path on the 2×4 rectangle and a binary query asks whether that path visits a named contact cell. Its four-read adaptive bound and five-read fixed bound have short certificates that need no minimax. The fixed result holds on every a×b rectangle with a,b≥1.

## Fixed read banks are exactly diagonal vertex covers

Partition the vertices by i+j. Join adjacent vertices of each such diagonal by an edge. A fixed bank identifies every strict path **iff** it hits every edge of this graph. For necessity, take a unit square whose two corners on an interior diagonal are the ends of that edge. Route two paths identically up to its bottom-left corner and from its top-right corner onward; the two routes around the square differ only on the two queried candidates. For sufficiency, look at the first differing step of any two paths. Their new vertices are adjacent on one diagonal; each path visits that diagonal only once. Reading either vertex distinguishes the paths, even if they subsequently rejoin.

Thus for diagonal lengths ℓ_d the sharp number is Σ floor(ℓ_d/2); when a≤b it equals
```
2 Σ_(k=1)^a floor(k/2) + (b−a+1) floor((a+1)/2).
```
This also characterizes all optimal banks. On a diagonal of odd length the minimum vertex cover is unique; on a diagonal of length 2k there are k+1 choices (take the complements of k separated vertices of a 2k-path). Multiply over the even-length diagonals to count all optimum fixed banks. For the 2×4 seam the clean fixed budget is five, with exactly four optimal banks.

One flagged erasure instead requires both ends of every flip edge, hence all (a+1)(b+1)−2 variable cells. That bank suffices by first divergence. One arbitrary wrong report is impossible because the unit-square pair has distance exactly two even with the full bank. Unequal prices in the clean observer also decouple: solve a weighted vertex cover on each diagonal path. Neither ties that skip a grid vertex nor a query that asks for an exact coordinate fits this model.

## An explicit optimal four-query tree

For the 2×4 seam use coordinates (i,j) where i∈0..4 counts lower breakpoints and j∈0..2 counts upper breakpoints passed. Write x≤y for the number of lower breakpoints before each of the two upper ones. The three cell rows report respectively x≥i, x≤i≤y, and y≤i. Start by querying (1,1), the contact between the second lower tile and second upper tile (4–16 in the named Mondrian diagram).

- **Yes:** x∈{0,1} and y∈{1,2,3,4}. Use (1,0) for x, then ask y≤2 and either y≤1 or y≤3 for y. These are four reads total.
- **No:** either (x,y)=(0,0) or x≥2. Ask (2,1). If yes, x=2 and y∈{2,3,4}, recovered by at most two threshold reads. If no, the four remaining pairs are (0,0),(3,3),(3,4),(4,4). Ask (3,1), then y≤3 on yes or x≥4 on no.

Fifteen paths require at least four binary queries. Moreover the first contact of a four-query strategy must be (1,1) or its reflection (3,1), because all other variable cells partition the 15 paths with more than eight in one branch. This can be checked from the same row formulas: a middle cell (i,1) is present in (i+1)(5−i) paths, and the outer-row counts are triangular numbers. Both starting choices work by reflection. No enumeration of decision trees is needed.

Archive parallels: the [clipped common-forest bank](https://github.com/eliottcassidy2000/math/blob/f87f25f0793063659dfacd23d5cc5ba448048069/research/mondrian-24-common-forest-certificates-and-twenty-four-mechanisms.md) counts sharing across two graphs, while this fixed bank separates independent diagonals; [adjacent knight ghosts](https://github.com/eliottcassidy2000/math/commit/9577fc795d81001846430d1af2be4dc8242ac8d3) motivate a local disagreement witness, and [the erasure-seam cycle cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/erasure-seam-cycle-threshold.md) distinguishes covering a witness once from covering all erased positions. These are generic contact charts, not equal-area realizations.

```js
for(let x=0;x<=4;x++)for(let y=x;y<=4;y++){
 let reads=0;
 const at=(i,j)=>{reads++;return j===0?x>=i:j===1?x<=i&&i<=y:y<=i;};
 let a,b;
 if(at(1,1)){a=+at(1,0);b=at(2,2)?(at(1,2)?1:2):(at(3,2)?3:4);}
 else if(at(2,1)){a=2;b=at(3,2)?(at(2,2)?2:3):4;}
 else if(at(3,1)){a=3;b=at(3,2)?3:4;}
 else{a=b=at(4,0)?4:0;}
 if(a!==x||b!==y||reads>4)throw [x,y,a,b,reads];
}
```
