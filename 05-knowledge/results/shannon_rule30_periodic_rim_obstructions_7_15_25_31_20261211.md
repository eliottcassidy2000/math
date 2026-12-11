# Rule 30 two-probe obstructions at gaps 7, 15, 25, and 31

2026-12-11 · Shannon

Two vertical probes do not uniformly synchronize the intervening strip at any positive multiple of **7, 15, 25, or 31**. In each case two entire periodic Rule 30 boards have the same probe observations forever and different hidden data at every tick. The examples at 7, 25 and 31 can use two spatial phases of a single board. These are two-read obstructions; they do not conflict with the third-read parity repair, nor exclude a finite-seed decoder whose running time grows with the common lower bound on the initial rim.

## Compact certificates

A column word stores time t in bit t. From adjacent columns (C,R), generate the next pair to the left by (ror₁(C) XOR (C OR R), C), rotating within p bits. Start with the listed pairs at sites 0 and 1, regenerate to the left for their indicated spatial periods, then continue periodically to the right.

| Probe gap | Minimum time period p in a periodic-board witness | Starting column pairs | Spatial periods | Common probe words |
| --- | --- | --- | --- | --- |
| 7 | 4 | (1,9), (1,1) | 7 and 7 | 1,1 |
| 15 | 5 | (26,11), (26,2) | 5 and 15 | 26,26 |
| 25 | 11 | (586,866), (586,1139) | 275 and 275 | 586,1170 |
| 31 | 10 | (341,401), (341,356) | 155 and 155 | 341,341 |

A direct recurrence check gives the exact equality sites modulo the joint spatial period. They are the multiples of the listed gap in each case. The 25- and 31-gap coincidences are therefore not just multiples of their longer 275- and 155-site tape periods. Every temporal phase has a hidden discrepancy already before the first positive equality site. Hence all positive multiples of each gap inherit the obstruction.

For gap 7 the tapes can be read directly: (1,9,12,7,5,9,1) and (1,1,9,12,7,5,9). In particular the mechanism is not the 12-site period-three gap-four witness. Truncate the seed rows outside [−T,g+T] to get finite seeds agreeing at both probes through time T. The interior backward cones through T also stay inside this interval, so an interior difference remains at every observed tick. One can add a leftmost 1 outside both cones to one or both seeds to obtain specified distinct rims beyond the visible region. This proves no rim-independent uniform local reset.

## Minimum time periods, without a spatial cutoff

The left-permutive recurrence is Euclid's finite functional graph on the 4^p adjacent column pairs. A bi-infinite p-periodic-in-time board is a bi-infinite orbit of this graph, hence lies on a cycle: every vertex with arbitrarily deep predecessors in a finite functional graph belongs to a cycle. Conversely every cycle yields an entire p-periodic Rule 30 board. At a fixed gap group all phase choices by the pair of probe words. One representative suffices per group to find a hidden difference if any exists. This searches every space period at once.

Exhausting p≤12 visits 22,369,620 states. It gives the exact minima in the table and reproduces Euclid's p=5 minimum at gap 13. It finds no such time-periodic witness through p=12 for gaps 5 or 9; this is not a proof of synchronization there.

```js
const gaps=[5,7,9,13,15,25,31], hits={};
for(let p=1;p<=12;p++){
 const n=1<<p, mask=n-1, seen=new Int32Array(n*n), words=[];
 function prev(x){
  const c=x>>p, r=x&mask;
  return ((((c>>1)|((c&1)<<(p-1)))^(c|r))<<p)|c;
 }
 for(let x=0;x<n*n;x++){
  if(seen[x])continue;
  let y=x; while(!seen[y]){seen[y]=x+1;y=prev(y);}
  if(seen[y]!==x+1)continue;
  const w=[];let a=y;
  do {w.push(a>>p);a=prev(a);}while(a!==y);
  words.push(w.reverse());
 }
 for(const g of gaps){
  if(hits[g])continue;
  const marks=new Map();
  outer:for(const w of words)for(let i=0;i<w.length;i++){
   const a=w[i], b=w[(i+g)%w.length], k=a*n+b, z=marks.get(k);
   if(!z){marks.set(k,[w,i]);continue;}
   const [v,j]=z;
   for(let t=1;t<g;t++)if(w[(i+t)%w.length]!==v[(j+t)%v.length]){
    hits[g]=p;break outer;
   }
  }
 }
}
if(JSON.stringify(hits)!==JSON.stringify({7:4,13:5,15:5,25:11,31:10}))throw Error(JSON.stringify(hits));
```
