# The 3,312 low-reserve phases have no nontrivial linear quotient

At the historical 62+96 split, [the shortfall spectrum](./hardy-gilbreath-boundary-phase-shortfall-spectrum.md) identifies 3,312 phases of reserve at most 8,720. The finite set is not invariant under **any** nonzero translation in the 62-dimensional phase code. Consequently an exact **fixed linear** bank deciding shortfall for all phases needs 62 independent bits: it must recover the whole phase, even though the bad band is tiny. This is a cost of classification at the old fixed cutoff, not a new bound on the multistage renewal.

There is an asymmetric shortcut for positive reports. Of the 64 physical phases, 25 coordinates are constant throughout the bad band, so the opposite reading at *any* of them alone certifies no shortfall. In contrast, shortest physical-coordinate certificates for actual shortfalls have the following distribution:
```
coordinate reads:       55   56   57   58   59   60   61
number of shortfalls:  622  767  863  720  283   55    2
```
In particular any adaptive physical-coordinate bank has worst-case cost at least 61 and at most 62. The exact adaptive optimum is not asserted.

## Why these finite tests suffice

The reference phase integrates the old suffix 62 times, each with boundary bit zero. Offsets from it have period 64 and are constrained just by even parity separately across even and odd indices: on each 32-address rail, the order-31 Pascal difference is the XOR of all 32 positions. Normalize each coordinate to its cheaper orientation. The minimum of these independent costs is 8,708; the two syndrome requirements can be met there. Thus the bad band is exactly the syndrome-valid flip sets of weighted cost at most 12. The list of weights follows from the actual old suffix beginning at absolute depth 7,915.

If a linear bank confuses no good/bad pair, the low-band set must be a union of its kernel cosets. Take any fixed low phase a. A translation stabilizing the low-band set must be a XOR b for some low phase b. Enumerating just these 3,312 candidates and testing invariance leaves only zero.

For an individual low phase let L be its unused budget below 8,720. An unqueried physical set permits exactly even flips within each rail. Give each edge the signed change in cost triggered by flipping from the actual phase. The maximum allowed increase for any fixed number of unqueried positions on a rail is minimized by taking those with the smallest signed changes: the maximum even-subset sum is coordinatewise nondecreasing. To evaluate it, take all positive changes; if their count is odd, either drop the smallest positive or add the largest nonpositive (when one exists). Sum the two rail maxima and compare with L. Trying the two unqueried counts yields the shortest certificate for that phase. These are instance certificates, not automatically implementable by one shared decision tree.

## Integer replay from the phase weights

The referenced spectrum replay constructs the old edge and the zero-seed reference word. For a direct cross-check, summing its ones by residue gives the 64 differences below, minimum independent cost 8,708 and cheaper orientation `dc665e30995b9b08` (hex).
```js
const w=[6,2,26,8,2,0,8,14,4,14,34,8,20,22,10,18,16,2,16,8,4,12,17,1,17,17,1,1,5,11,5,21,9,7,27,7,7,9,7,19,9,31,3,17,11,15,3,19,7,9,7,1,15,1,25,19,15,5,21,7,5,9,7,15];
const p=0xdc665e30995b9b08n,E=0x5555555555555555n,O=E<<1n,A=[];
function parity(x){let a=0;while(x){a^=1;x&=x-1n;}return a;}
function walk(i,rem,f){
  if(i===64){const z=f^p;if(!parity(z&E)&&!parity(z&O))A.push([z,f,rem]);return;}
  walk(i+1,rem,f);
  if(w[i]<=rem)walk(i+1,rem-w[i],f^(1n<<BigInt(i)));
}
walk(0,12,0n);
const S=new Set(A.map(x=>x[0])),z0=A[0][0];
const K=A.map(x=>x[0]^z0).filter(h=>A.every(x=>S.has(x[0]^h)));
let vary=0n;for(const [z] of A)vary|=z^z0;
function maxima(a){
  a.sort((x,y)=>x-y);
  let sum=0,n=0,least=0,nonpos=-Infinity,out=[0];
  for(const v of a){
    if(v>0){if(!n)least=v;n++;sum+=v;}else nonpos=v;
    out.push(n%2?Math.max(sum-least,sum+nonpos):sum);
  }
  return out;
}
const hist=new Int32Array(65);
for(const [,f,L] of A){
  const s=w.map((a,i)=>(f>>BigInt(i))&1n?-a:a);
  const x=maxima(s.filter((_,i)=>i%2===0)),y=maxima(s.filter((_,i)=>i%2));
  let best=0;for(let i=0;i<x.length;i++)for(let j=0;j<y.length;j++)
    if(x[i]+y[j]<=L)best=Math.max(best,i+j);
  hist[64-best]++;
}
if(A.length!==3312||K.length!==1||K[0]!==0n||vary!==0x7a2f557b7cba497bn||
  String(Array.from(hist.slice(55,62)))!=="622,767,863,720,283,55,2")
  throw Error("failed");
```
