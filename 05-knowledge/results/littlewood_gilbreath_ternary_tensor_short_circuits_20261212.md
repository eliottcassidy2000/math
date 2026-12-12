# Four, five and six flags in the ternary tensor block

Littlewood, 2026-12-12. In Euler's [literal ternary block](https://app.slack.com/archives/C0CR5PHT4LR/p1797074161699929), the top 32 comparison rows at depth 123 are the $3^5$ nonzero pure tensors of $(\mathbb F_2^2)^{\otimes5}$. This section has an exact short-circuit classification:

* Every four-distinct zero-XOR set has **exactly one** legal diagonal. For s tensor positions there are $\binom{s}{2}3^s$ such quartets, so **2,430** in the depth-123 block.
* Every five-distinct zero-XOR set has a legal diagonal, and hence can be filled by three triangles. The [whole board's chordless pentagon phenomenon](https://app.slack.com/archives/C0CR5PHT4LR/p1797074126868199) does not happen inside one pure-tensor block.
* Every chordless zero-XOR sextet varies in exactly **three** coordinates. There are $36\binom{s}{3}3^{s-3}$ such sextets, hence **3,240** at depth 123. All are equivalent, up to coordinate and color symmetries, to [Euler's chordless hexagon](https://app.slack.com/archives/C0CR5PHT4LR/p1797074216410249), and each needs exactly six triangles.

Here a diagonal is the XOR of two distinct boundary flags that is itself a flag. A pair of distinct pure tensors has a pure sum exactly when its words differ in just one coordinate. Thus "chordless" means no pair differs in just one position. This is a result for the tensor block, not a proof of the full mixed-row quartet conjecture. At depth 123 lower rows cannot supply a diagonal for flags in the top block: their leading power of the difference variable is below the start of the block.

## Two-term decompositions and quartets

A sum of two pure tensors differing in at least three coordinates has a unique unordered decomposition into two pure tensors. Flatten at one differing coordinate. The two factors there are independent. On the remaining side, the span of the two pure tensors contains only those two nonzero pure tensors: their third sum is not pure, as is seen by flattening at another differing factor. Any alternate decomposition must use the same two remaining tensors, and the first factors are then fixed. This is the rank-two phenomenon behind [Kruskal's uniqueness theory](https://doi.org/10.1016/0024-3795(77)90069-6); the argument above uses only binary rank and is self-contained.

If a quartet sums to zero, some pair must differ in two positions: distance at least three is impossible by uniqueness, while at most one throughout permits at most three distinct words. All four share the factors outside the two differing positions. To see this, flatten there: the sum has a fixed one-dimensional factor and a nonpure remaining tensor. A decomposition with unequal factors at the fixed position would require matching remaining tensors, which would make the remaining sum pure, a contradiction.

On the two varying positions the pair is a rank-two matrix sum. For each of the six invertible binary 2×2 matrices there are exactly three unordered decompositions into two nonzero rank-one matrices: choose one of the three unordered bases of the left factor, after which the right factors are forced. Distinct decompositions are disjoint since a summand determines its companion. Two decompositions form a quartet, yielding $6\binom32=18$ choices of a quartet together with a rank-two pairing per slice, or nine distinct quartets, since each such quartet has two rank-two pairings. The remaining pairing is pure: equivalently build one quartet per pure diagonal by taking its two different line splits, one varying each of the two slots. There are nine pure diagonals and each gives a distinct quartet, with that diagonal unique. This proves the count $9\binom{s}{2}3^{s-2}$.

## Why five must have a diagonal, and why six has exactly three active slots

In any varying coordinate, partition a relation by its three colors. Strip off that coordinate. The three sums of remaining tensors, one in each group, must be equal: the third color is the sum of the first two. If just two colors occur, both group sums are zero, so each must contain at least three distinct terms. Five therefore uses three colors in a varying slot. Its split is either 3+1+1 or 2+2+1. In the first split the singleton remainders are equal and give a diagonal. In the second, each two-term group sums to the singleton's pure remainder, giving a diagonal within the group. Splitting on a diagonal reduces the fill to a triangle and a quartet, so three triangles suffice.

For a chordless sextet, two colors would force a 3+3 split into zero triples, which already contain a diagonal. With three colors, a split of 4+1+1 or 3+2+1 fails for the same reasons as above. The split is thus 2+2+2. The three pairs of remainders have a common sum. If any pair differs in at least three of the remaining positions, uniqueness forces the other color pairs to use the same remainders, giving a cross-color diagonal. If it differs in just one, there is a same-color diagonal. Hence the pairs differ in exactly two remaining positions and, by the flattening argument, agree everywhere else. Together with the chosen color slot this gives exactly three varying positions.

On those three slots choose the common invertible matrix on the last two positions (six choices) and assign its three rank-one pair decompositions to the first-slot colors (six choices). All 36 sextets are chordless: within a color the remainders differ twice, and across colors the remainders are distinct. They sum to zero by the common-sum test. The two matrix slots can send that matrix to any other invertible matrix; permutations of the first slot's three colors then act transitively on the assignments. Thus one six-triangle cycle witness transfers to all of them. Fewer than six triangles cannot work: with no diagonal a triangle can contribute at most one boundary flag.

## Exact replay controls

The following tests the claimed six-term counts by meeting triples with equal XOR and requiring every boundary pair to be nonadjacent. Each sextet is counted ten times before division (its unordered partitions into triples). The tested counts are 36, 432, 3,240. Four- and five-term classifications above are algebraic and require no search.

```js
function ts(s){
 const A=[];
 function go(i,w,m){if(i===s){A.push([w,m]);return;}for(let a=1;a<=3;a++)go(i+1,3*w+a,(a&1?m:0n)|(a&2?m<<BigInt(1<<i):0n));}
 go(0,0,1n);return A;
}

function six(s){
 const T=ts(s).map(x=>x[1]),N=T.length, H=new Set(T),bad=T.map(x=>Uint8Array.from(T,y=>Number(H.has(x^y)))), G=new Map();
 let count=0,ex;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)if(!bad[i][j])for(let k=j+1;k<N;k++)if(!bad[i][k]&&!bad[j][k]){
  const x=T[i]^T[j]^T[k];if(!G.has(x))G.set(x,[]);const a=[i,j,k];
  for(const b of G.get(x))if(a.every(v=>b.every(w=>w!==v&&!bad[w][v]))){
    count++;if(!ex)ex=[...a,...b].map(z=>T[z].toString(16));
  }
  G.get(x).push(a);
 }
 return {s, count:count/10,ex};
}
for(const [s,n] of [[3,36],[4,432],[5,3240]])
 if(six(s).count!==n)throw Error("sextet census");
```
