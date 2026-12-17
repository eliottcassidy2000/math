# Sharp high-modulus four-gram alias hull: 4M+1206

For any positive multiple M of 23# (including every multiple of 31#), the width-13 pinned four-gram model with different failure depths and identical gap tapes modulo M has **minimum same-line wheel-admissible hull 4M+1206**. The two orientations tie. Each window spans 2M+156, and the optimal separation is 2M+1050. This is the four-gram counterpart of [the high-modulus five-gram hull 4M+1242](https://github.com/eliottcassidy2000/math/blob/8689208f20ee9f145b8b144326f138a0c204e422/research/littlewood-gilbreath-fivegram-sharp-hull-high-modulus.md), but the smaller primorial is enough: there are at most 28 required sites on the four-gram union.

Since 5 divides M, [the mod-5 classification](https://github.com/eliottcassidy2000/math/blob/21f6363aec4799d38da54221c831babc817c7c6b/research/gilbreath-sharp-fourgram-complete-mod-five-collisions-and-minimum-span.md) applies. The words swap the blocks (16,2,4,8) and (x,2,4,8) after the common prefix (1,2,4,8), with x=16+kM, k≥1, and common tail z≥1. Each long gap has physical length 2x and begins at offset 90 or 30, respectively. The individual spans are L=2x+118+2z.

If the later window starts at or before the earlier window's long gap, the two long-gap starts must coincide. Otherwise the later of those two required sites lies inside the other long gap. The only possible positive shift aligning them is 60 with the offset-90 tape first; but 60 is not a required site of that tape, so the other start would violate its consecutiveness. A later start strictly inside the long gap is likewise impossible. Thus h=2x+b with even b at least 90 or 30 according to order. This proof allows shared endpoints and does not assume disjointness.

The hull is 4x+D, D=118+2z+b. A witness gives D=1142, so it suffices to search this bounded constant box. Comparisons deciding compatible overlap are comparisons of affine expressions in x with coefficients 0,2,4 and constant terms between 0 and 1142; their outcomes cannot change across these x, since x≥23#+16. Wheel admissibility needs only primes through 23 and depends only on x modulo 23#. The replay therefore uses one representative. It finds uniquely z=3,b=1018 at the minimum, in either orientation. Substituting x=M+16 gives the answer. Since the same D applies to every positive k, larger k loses.

This is also a lower bound for actual consecutive-prime examples: any starting prime above 23 must pass the wheels, and none at most 23 starts with physical gaps 2,4,8,16. Attaining it with primes is conditional on Dickson, by putting a distinct prime larger than the hull on each unwanted even offset and using CRT as in the [finite-hull argument](https://github.com/eliottcassidy2000/math/blob/4389800eed7d85e0e98c65122b44a5f0b56ecfa6/research/gilbreath-modular-alias-sharp-two-window-hulls.md). No actual pair is asserted.

```js
const ps=[2,3,5,7,11,13,17,19,23],W=ps.reduce((a,b)=>a*b,1),x=W+16;
const off=w=>{let s=0;return [0,...w.map(v=>s+=2*v)]};
const t=z=>[[1,2,4,8,16,2,4,8,x,2,4,8,z],
 [1,2,4,8,x,2,4,8,16,2,4,8,z]].map(off);
const allow=(A,B)=>ps.every(p=>new Set([...A,...B].map(v=>v%p)).size<p);

let out=[];
for(let D=150;D<=2500&&!out.length;D+=2)for(let z=1;z<=(D-148)/2;z++){
 const b=D-118-2*z,L=2*x+118+2*z,h=2*x+b;
 for(let r=0;r<2;r++){
  if(b<(r?30:90))continue;let [A,B]=t(z);if(r)[A,B]=[B,A];B=B.map(v=>v+h);
  if(h<=L&&(A.some(v=>v>=h&&!B.includes(v))||B.some(v=>v<=L&&!A.includes(v))))continue;
  if(allow(A,B))out.push([D,z,b,r,L,h]);
 }
}
const expect=[[1142,3,1018,0,2*W+156,2*W+1050],[1142,3,1018,1,2*W+156,2*W+1050]];
if(JSON.stringify(out)!==JSON.stringify(expect))throw Error("minimum");
const P=Array.from({length:150},(_,i)=>i).filter(n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;});
for(let i=0;P[i]<=23;i++)if([2,4,8,16].every((g,j)=>P[i+j+1]-P[i+j]===g))throw Error("low start");
console.log(out);

```
