# The depth-25 prime fibre needs only two later rows under mixed faults

On [Weil's 128 actual-prime depth-25 lanes](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md), a fixed bank of **12 named cells stopping at depth 27** corrects one wrong bit and one announced erasure. Twelve is optimal even adaptively with unrestricted binary queries. Depth 27 is the earliest depth for a **12-read fixed bank**: stopping at 26 requires at least 16 fixed reads. Keeping all eight base phases in an optimal fixed bank instead forces depth 31. All claims are about parity on the given fibre.

| depth | zero-based positions |
|---|---|
| 25 | 2, 4, 8, 14 |
| 26 | 2, 6, 7, 11 |
| 27 | 1, 5, 7, 11 |

The exact nonzero weight enumerator is 39 z^4 + 48 z^6 + 39 z^8 + z^12. Distance four suffices: after one announced erasure it is at least three, permitting correction of one wrong bit. To rule out 11 adaptive attempts, erase the first one. The remaining ten binary reports would need disjoint sets of eleven transcripts for each of 128 states (no lie or a lie at one of ten locations), but 128·11>2^10.

## The two simultaneous tight cycle cuts

Across every adjacent two-phase flip, a base read and a depth-26 read each contribute to exactly two of the eight distances; a depth-27 read contributes to four. If n_i is the number of reads i rows above depth 25, distance four requires
```
2(n0+n1+n2)+2 n2 >= 32.
```
Across every two-phase flip at separation two, a base read and a depth-27 read contribute to two distances, while depth 26 contributes to four. Hence also
```
2(n0+n1+n2)+2 n1 >= 32.
```
These counts follow from the cut of a singleton or a two-point support in each of the two phase graphs. The first graph is the eight-cycle, the second is two four-cycles. A two-point support cuts two edges if its points are adjacent and four otherwise. In particular n2=0 at depth 26 forces at least 16 reads, agreeing with the [two-row cycle bound](https://github.com/eliottcassidy2000/math/blob/66c56c618aa74506fdf07274b68e2d95af44f4b7/research/weil-gilbreath-two-row-cycle-sharp-budget-and-depth27-bank.md). With 12 reads at depth 27, both n1 and n2 must be at least four, so **at most four base reads** are possible. The displayed bank retains exactly four and attains equality on both cycle cuts. The two skip lengths are complementary rather than interchangeable.

## Exact replay

```js
const S=[[0,2],[0,4],[0,8],[0,14],[1,2],[1,6],[1,7],[1,11],[2,1],[2,5],[2,7],[2,11]];
const wt=x=>{let c=0;for(;x;x&=x-1)c++;return c};
const P=S.map(([t,i])=>{
 if(i>=15-t)throw Error("unavailable cell");
 let m=0;
 for(let j=0;j<=t;j++)if((j&t)===j)m^=1<<((i+j)%8);
 return m;
});
let out=Array(13).fill(0);
for(let x=1;x<256;x++)if(!(wt(x)&1))out[P.reduce((s,m)=>s+(wt(m&x)&1),0)]++;
if(out.join(",")!=="0,0,0,0,39,0,48,0,39,0,0,0,1")throw Error("distance");
```

This is a different bank from [the systematic optimum](https://github.com/eliottcassidy2000/math/blob/c5c9f7ec6586bca5378f969e3f424608e41e54c8/research/hardy-gilbreath-dyadic-phase-one-lie-one-erasure-optimal.md). It does not certify the prime magnitudes or the leading Gilbreath column.
