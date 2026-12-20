# Row 238 has no one-position obstruction on the doubled prime seed

**Exact finite result.** On every prefix through 16,777,216 half-gaps, changing only one cumulative candidate position cannot alter row 238, even if the replacement position is allowed to be arbitrary composite, with no divisibility filters. The gap bands remain the original singletons or pairs at difference two, and the starting position 3 is fixed. Consequently the eight-test lower-bound method at row 174, which used one counterfeit prime position per witness, cannot directly prove any positive lower bound at row 238. New witnesses must use at least two simultaneously wrong positions.

## Why the two scans suffice

If the only wrong position is internal, the two adjacent half-gaps must change by opposite amounts. Each amount is forced by that gap's band and is either +2 or -2. If the only wrong position is the final position of the currently arrived prefix, only the last half-gap changes. Any row-238 cell is a function of its 239 source half-gaps and persists in all longer prefixes. Thus the internal case can be checked against the full reference array; the endpoint-only case is exactly one new right-ending diagonal.

## Exact executions

1. Use the published `adjScan` in [the eight-million balanced-witness census](https://github.com/eliottcassidy2000/math/blob/d1658baa57e2caf4e1f15d1dc139361e244b0c45/research/shannon-gilbreath-eight-million-adjacent-balanced-witness-census-eight-lower.md) with `adjScan(16777216,238)`. It tested **6,042,639** edits, using **1,365,156,972** local comparisons; the surviving list was empty.
2. The right-edge scan below checked every eligible terminal edit. All eligible diagonals long enough to reach row 238 agree by at most row **228**. Once a new diagonal agrees with the true diagonal at one height, the unchanged preceding diagonal forces agreement higher up.

```js
function scan(N,D){let limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),raw=new Uint8Array(N),P=new Int32Array(N+1);let j=0,prev=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){raw[j]=(p-prev)/2;P[++j]=p;if(j===N)break}else P[0]=p;prev=p}if(j!==N)throw Error('sieve');let a=new Uint8Array(D+1),b=a.slice(),out=[],max=0;for(let j=0;j<N;j++){let x=raw[j],h=Math.min(j,D);b[0]=x;for(let d=1;d<=h;d++)b[d]=Math.abs(a[d-1]-b[d-1]);if(x>=3){let z=x+((Math.floor((x-3)/2)&1)?-2:2),p=P[j+1]+2*(z-x),d=0;for(;d<h&&z!==b[d];d++)z=Math.abs(a[d]-z);if(j>=D){if(d===D&&z!==b[d])out.push([j,p,x,z,b[d]]);else max=Math.max(max,d);}}[a,b]=[b,a]}return {max,out}}
const a=scan(16777216,238);
if(a.max!==228||a.out.length)throw Error(JSON.stringify(a));
```

This is not a zero-test certificate: arbitrary combinations of individually harmless edits can still create a fault. In particular it gives no sparse-panel optimum for the doubled seed.
