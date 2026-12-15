# Closing the far-compensator gap in the 248 two-gap experiment

Use [Euler's all-even transfer model](https://github.com/eliottcassidy2000/math/blob/dae9c1c8b1629fc513935f29cfc5487a37346df5/research/gilbreath-248-fixed-span-all-even-transfers-wheel.md): increase the actual gap 248 ending at prime rank k by an even amount d>0, decrease one other gap ending at k+j by d, keep the untouched outer labels, and require the same 248-patch guard. The checked range −234≤j≤180 left no repair with all altered labels prime, but left of it the straight cone did not exclude d∈{2,4,6,8}. The same omission could occur beyond +180 to the right. No further full guard replay is required.

For j<−234, the only modified gap in the depth-235 cone ending at k is the marked endpoint gap. The same is true for every j>0. Its anchor toll is 252, the sum of the unchanged folded edge magnitudes. If d≥10, the input 248+d is beyond that toll, and successive differences just subtract the tolls: the terminal height is 248+d−252=d−4≥6. The tested guard requires this cell to be at most four. Thus only the four even transfers 2,4,6,8 can pass the guard outside the original search range.

For a left compensator, all moved labels have shift −d. A sufficiently distant left compensator shifts both final labels before the gap. For a right compensator, the shifts are +d and a sufficiently distant compensator shifts the first three labels at and after k. Here are fixed witnesses for all four transfer sizes; all numbers exceed their displayed divisors.

| d | Left moved offset and composite | Divisor | Right moved offset and composite | Divisor |
|---:|---|---:|---|---:|
| 2 | −1: 191912781 | 3 | 0: 191913033 | 3 |
| 4 | −2: 191912763 | 3 | 0: 191913035 | 5 |
| 6 | −1: 191912777 | 7 | +2: 191913055 | 5 |
| 8 | −1: 191912775 | 5 | 0: 191913039 | 3 |

The original finite search covers every remaining j. Its sole small-wheel survivor moves the label at k to 191913037. The explicit factorization is **191913037=457·463·907**, as independently checked in the [monotone compensation replay](https://github.com/eliottcassidy2000/math/blob/79116ea7401ed76d71075df6ba527defed07f5dc/research/gilbreath-248-two-sided-monotone-compensation-local-cutoff.md). The factor printed in the original all-even note was a transcription error and is not used here. Together the results exclude **all positive even two-gap transfers at any compensator distance**, even if the demand is only primality of every moved label rather than consecutivity. This is a statement about the specified synthetic repair of a fixed actual guard; it does not furnish a bound for other consecutive-prime patches.

There is also a simpler distinction for consecutivity alone: before even checking altered labels, every such transfer leaves one old endpoint of the expanded gap fixed, so its other old endpoint is a prime strictly inside the new interval. Thus no choice of compensator, even without a guard, can create an actual consecutive-prime gap in this one-sided expansion model. The wheel argument is stronger for this fixture because it detects a composite *among the named shifted labels*, independently of the missed interior prime.

## Local replay

```js
const P0=191913031,L=P0-11000,R=P0+9000,mark=new Uint8Array(R-L+1);
for(let p=2;p*p<=R;p++)for(let j=Math.ceil(L/p)*p;j<=R;j+=p)mark[j-L]=1;
const P=Array.from(mark).flatMap((x,i)=>x?[]:[L+i]),k=P.indexOf(P0),MIN=-80,MAX=180,lo=k+MIN-172;
if(P[k-1]!==191912783||lo<0||k+MAX>=P.length)throw Error("anchor");
const gaps=P.slice(lo+1,k+MAX+1).map((v,i)=>v-P[lo+i]),slot=k-lo-1;

let b=gaps.slice(slot-234,slot),s=0;
while(b.length){s+=b.at(-1);b=b.slice(1).map((x,i)=>Math.abs(x-b[i]));}
if(s!==252)throw Error(s);
const W=[
 [-1,2,-1,191912781,3],[-1,4,-2,191912763,3],
 [-1,6,-1,191912777,7],[-1,8,-1,191912775,5],
 [1,2,0,191913033,3],[1,4,0,191913035,5],
 [1,6,2,191913055,5],[1,8,0,191913039,3]
];
for(const [t,d,j,n,p] of W)if(P[k+j]+t*d!==n||n%p||n<=p)throw Error([t,d,j,n,p]);
console.log({toll:s,witnesses:W.length});
```
