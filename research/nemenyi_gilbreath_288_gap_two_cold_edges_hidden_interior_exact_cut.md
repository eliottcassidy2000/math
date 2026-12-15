# Both straight edges cool before the interior on the 288-gap fixture

Take the actual consecutive primes **1294268491,1294268779** with gap 288. The two straight cones with that donor at an endpoint are both at most four by depth 260, yet the interior reaches eight at depth 260 and six at depth 263. Thus tracking **both** straight donor edges would still certify cap four too early, on an actual prime tape. This strengthens the [single-edge failure at the 282 gap](https://github.com/eliottcassidy2000/math/blob/8a65541154fee05f1513e45b0fab8deecec05b8a/research/nemenyi_gilbreath_282_gap_expires_depth_235_and_exact_endpoint_cut.md).

The numerical separation can be priced exactly. Hold the two real flanks fixed and replace only the marked gap by a hypothetical even H≥0. All units in this note are raw gaps, not half-gaps. At each listed depth we tested **all cones containing the donor**, not just the maximal cone of the reference tape. The third column's accepting set is exactly the even part of [0,cut].

| Depth | Largest H accepted by the two edges jointly | Largest H accepted by the entire donor collar | Actual left/right straight-edge heights | Actual interior maximum, including the edges |
| ---: | ---: | ---: | --- | ---: |
| 245 | 276 | 262 | 16, 2 | 30 |
| 260 | 288 | 282 | 4, 2 | 8 |
| 261 | 288 | 282 | 4, 2 | 6 |
| 262 | 288 | 282 | 4, 0 | 6 |
| 263 | 290 | 282 | 2, 0 | 6 |
| 264 | 292 | 288 | 0, 2 | 4 |

At depth 263 the height-six cone starts at **1294264957** and ends at **1294270531**. At that depth the straight-edge cutoff overstates the full collar cutoff by eight. At depth 264 the actual gap is precisely the last passing even gap, so a two-unit increase would reintroduce an interior failure with both edges still cold.

## Exact domain reduction

For a straight edge the fold is a unary chain of |x−b| with b the exposed edge of a fixed flank. Pull cap four backward. When b does not exceed the current cutoff C, the entire inverse image in nonnegative numbers is [0,C+b]. All steps satisfy this at both edges and every depth in the table. Hence their joint cutoff is an absolute upper bound on acceptable H, so the finite replay covers every possible nonnegative even H, not just a neighborhood of 288. For each H below that cut, a tape of 2d−1 gaps centered on the donor contains precisely the d length-d windows in question. This certifies sharp cutoffs for synthetic single-gap changes with fixed flanks; only the reference H=288 is asserted to be a consecutive-prime fixture. No claim is made about a global first breaker or the prime-2 wall.

## Standalone replay

```js
const p=[];
for(let x=1294258001;x<=1294280001;x+=2){
 let t=3;for(;t*t<=x&&x%t;t+=2){}if(t*t>x)p.push(x);
}
const a=p.slice(1).map((x,i)=>x-p[i]), k=p.indexOf(1294268491);
if(k<264||a.length-k<265||a[k]!==288)throw Error("sieve");
function drivers(v){
 const b=[];for(let j=0;j<263;j++){b.push(v[0]);v=v.slice(1).map((x,i)=>Math.abs(x-v[i]));}
 return b;
}
const left=drivers(a.slice(0,k).reverse()), right=drivers(a.slice(k+1));
for(const [d,C,B,l,r,w] of [[245,276,262,16,2,30],[260,288,282,4,2,8],[261,288,282,4,2,6],[262,288,282,4,0,6],[263,290,282,2,0,6],[264,292,288,0,2,4]]){
 function edge(b,h){
  b=b.slice(0,d-1);
  let c=4;
  for(let j=b.length;j--;){if(b[j]>c)throw Error("reverse cap");c+=b[j];}
  return [c,b.reduce((x,y)=>Math.abs(x-y),h)];
 }
 const [cl,l0]=edge(left,288),[cr,r0]=edge(right,288);
 if(Math.min(cl,cr)!==C||l0!==l||r0!==r)throw Error("edge values");
 const seed=a.slice(k-d+1,k+d), u=new Int32Array(seed.length);
 function collar(H){
  u.set(seed);u[d-1]=H;
  for(let t=1;t<d;t++)for(let j=0;j<u.length-t;j++)u[j]=Math.abs(u[j+1]-u[j]);
  return Math.max(...u.slice(0,d));
 }
 for(let H=0;H<=C;H+=2)if((collar(H)<=4)!==(H<=B))throw Error("collar cutoff "+d+" "+H);
 if(collar(288)!==w)throw Error("actual maximum");
 if(d===263){let i=k-d+1+u.slice(0,d).indexOf(w);if(p[i]!==1294264957||p[i+d]!==1294270531)throw Error("last cell");}
}
```
