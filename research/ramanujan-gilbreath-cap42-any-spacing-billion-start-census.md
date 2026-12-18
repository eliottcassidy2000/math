# Cap-42 prime windows through one billion: remove the spacing restriction

The candidate half-offset patterns from the [cap-42 classification](https://github.com/eliottcassidy2000/math/blob/51aa7e92fa8f5695b91ac6859075e99f73920d7d/research/gilbreath-width-seven-moment-collision-sharp-gap-caps-35-55.md) give ordinary offsets
```
A = (0,2,42,54,68,80,120,144)
B = (0,2,44,50,72,78,120,144).
```
The [minimum-spacing vetoes](https://github.com/eliottcassidy2000/abstract-structures/blob/f202e01d71d4e3a28f6ba33d51cf19d1824ef5de/abstract-concepts/gilbreath-cap42-two-minimal-spacing-sharp-prime-cutoffs.md) go much higher at spacings 150 and 210. A different scan removes the spacing constraint entirely and additionally tests the unmarked positions within either individual window.

For starts strictly below 10^9:

| Window | All 8 marks prime | 8 consecutive primes |
|---|---:|---:|
| A | 43 | 0 |
| B | 97 | 0 |

In particular no pair of these specified oriented windows with even its *first* start below 10^9 is a consecutive-prime witness, no matter how late the second start is. This does not cover a reflected pattern unless explicitly scanned. If instead both starts must be below 10^9 and only the 16 marked entries must be prime, the sharp nearest disjoint pairs are:

| Order | Earliest difference attained (minimum spacing) | Attaining starts |
|---|---:|:---|
| A then B | 780 | 29, 809 |
| B then A | 6150 | 809, 6959 |

The single-window census and nearest joins are separate from a small-prime wheel survival calculation. Primality is exact by segment sieving; the halo carries the full 144-offset window even across segment boundaries. A start of 2 fails since its offset 2 is composite, so no even starts need be tracked. The consecutive check counts *all* primes in the interval, not just the eight marked candidates. The nearest join keeps the largest eligible first start for each second start, making the minimum exact over the two sorted lists. Neither lower bound is asymptotic.

```js

const H=[[0,2,42,54,68,80,120,144],[0,2,44,50,72,78,120,144]], B=1e9;
const top=Math.ceil(Math.sqrt(B+144)),pr=[];for(let p=3;p<=top;p+=2){if(!pr.some(q=>q*q<=p&&p%q===0))pr.push(p)}
const V=[[],[]],W=[[],[]];
for(let L=1;L<B;L+=2e6){
 const a=new Uint8Array(1000072);a.fill(1);if(L===1)a[0]=0;
 for(const p of pr){if(p*p>=L+2*a.length)break;let m=Math.max(p*p,Math.ceil(L/p)*p);if(!(m%2))m+=p;for(let k=(m-L)/2;k<a.length;k+=p)a[k]=0;}
 for(let i=0;i<1e6;i++){
  if(!(a[i]&&a[i+1]&&a[i+60]&&a[i+72]))continue;
  for(let j=0;j<2;j++){
   if(!H[j].every(h=>a[i+h/2]))continue;
   const n=L+2*i;V[j].push(n);
   if(a.subarray(i,i+73).reduce((s,x)=>s+x,0)===8)W[j].push(n);
  }
 }
}
const best=(A,B)=>{let d=Infinity,pair=[];let i=0;for(const b of B){while(i<A.length&&A[i]<=b-145)i++;if(i&&b-A[i-1]<d){d=b-A[i-1];pair=[A[i-1],b]}}return [d,pair]};
const result={range:B,marked:V.map(a=>a.length),consecutive:W.map(a=>a.length),markedNearest:[best(...V),best(V[1],V[0])],consecutiveNearest:[best(...W),best(W[1],W[0])],first:W.map(a=>a.slice(0,8))};
if(JSON.stringify([result.marked,result.consecutive,result.markedNearest])!==
   JSON.stringify([[43,97],[0,0],[[780,[29,809]],[6150,[809,6959]]]]))throw Error("census");
```
