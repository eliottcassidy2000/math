# The entire two-row fixed-distance ladder on dyadic seams

Take Weil's [even h-phase fibre](https://github.com/eliottcassidy2000/math/blob/cb39126bca1bf0be1dcb9aeedceac253ba51eecc/research/weil-gilbreath-depth25-full-chord-fibre-and-optimal-prefixes.md) at lane length 2h-1, h a power of two at least 4. Use only the starting row and the immediately following row. The exact fixed bank size at requested distance d is h-1 for d=1, and **hd/2** for every d=2,3,4,5,6. Distance 7 is impossible. This extends [Weil's two-row cycle count](https://github.com/eliottcassidy2000/math/blob/66c56c618aa74506fdf07274b68e2d95af44f4b7/research/weil-gilbreath-two-row-cycle-sharp-budget-and-depth27-bank.md) to two lies and mixed faults. In particular the 128 actual-prime lanes at depth 25 need **20** reports for two lies and **24** for two lies plus one erasure, if the bank stops at depth 26. This is a fixed-bank result, not an adaptive lower bound.

## A weighted cycle

Let c_i be the number of chosen starting-row cells of phase i, and e_i the number of chosen next-row cells reading the adjacent XOR between i and i+1 modulo h. The physical upper bounds are c_i<=2 except c_(h-1)<=1, and e_i<=2 except e_(h-2),e_(h-1)<=1. For a nonempty even flipped set T the transcript distance is c(T)+e(∂T), a vertex-weighted cut. Sum over just the h adjacent pairs T. Each vertex report and each edge report appears twice, so any bank of distance d needs at least hd/2 reads. In the full bank choose T={h-2,h-1}: its distance is 2+1+2+1=6, ruling out d>=7.

## Attainment

For d=1 the h-1 independent phase bits are optimal by dimension; for d=2 read all h phases once. At d=3 and h>=8, set e_i=1 and read the odd phases only, once each. Adjacent pairs have weight exactly three; any other nonempty proper even set either has at least four boundary edges or is an interval containing an odd phase. The full set costs h/2>=4. For h=4 at d=3 use c_i=1 and e_0=e_1=1 with the other e_i zero; the six even pairs and full set pass directly.

For d=4 use c_i=e_i=1. For d=5 use e_i=1 and c_i=2 on even phases, 1 on odd phases. For d=6 use c_i=1 except c_0=c_(h-2)=2, and e_i=2 except e_(h-2)=e_(h-1)=1. In each of these three cases every adjacent pair attains equality in the lower bound. A nonadjacent pair has four boundary edges and at least two vertex units. A proper even set of size at least four has at least two boundary edges and at least four vertex units. The full set also has enough weight (at d=6 its weight is h+2). This certifies every difference, not just the adjacent ones.

The distance-six extremizer is the useful switch: rather than spend the spare cells mostly on repeated phase reports, buy both copies of almost every adjacent XOR and double just the two named phases at the missing-copy seam.

```js
for(const h of [4,8,16])for(let d=2;d<=6;d++){
 const c=Array.from({length:h},(_,i)=>d===3&&h>4?i%2:d===5?2-i%2:d===6?1+(i===0||i===h-2):1);
 const e=Array.from({length:h},(_,i)=>d===2?0:d===3&&h===4?+(i<2):d===6?1+(i<h-2):1);
 const sum=a=>a.reduce((a,b)=>a+b,0);
 if(sum(c)+sum(e)!==h*d/2||c[h-1]>1||e[h-2]>1||e[h-1]>1)throw Error("cells");
 let m=Infinity;
 for(let a=1;a<1<<h;a++){
  if(a.toString(2).replaceAll("0","").length%2)continue;
  let s=0;
  for(let i=0;i<h;i++)s+=c[i]*(a>>i&1)+e[i]*((a>>i^a>>((i+1)%h))&1);
  m=Math.min(m,s);
 }
 if(m!==d)throw Error("distance");
}
```

No constraint on absolute magnitudes or on the leading Gilbreath wall is claimed.
