# Degree ten is impossible through width 33,554,432 in the four-hole frozen model

This extends [Euler's all-shape decic exclusion through 2²³](https://github.com/eliottcassidy2000/math/blob/e83953c86cdce53cb14d408dbff4001dbb42b309/research/gilbreath-four-hole-decic-lattice-exclusion-8388608.md). Width 2²⁴ has no integral candidate; width 2²⁵ has just **(x,z)=(512,1024)** with either starting parity and lone mask 10. Its first moment forces precisely **510** reversals. That is far too few to pay the third centered moment, uniformly in the placement. The next possible dyadic decic width is **2²⁶**, not asserted attainable. As before, this is a theorem for frozen probes, not the prime-gap wall.

## Fast exact jet

In the [width-free Newton screen](https://github.com/eliottcassidy2000/math/blob/838f428ebcee257af36e8181eabac42e1d2d9d2a/research/gilbreath-octic-all-shapes-newton-christoffel-cutoff.md), take coefficients k=0 through 6 of the defect jet in s=y²−1. The cleared denominator is 2·8^(k+2)·(k+2)!, with 2-part at most 2³². Dyadic-binomial terms have no odd denominator. Compute each falling product in that modulus with Math.imul: the low 32-bit product suffices for every stage. All subsequent additions and multiplications by the small scalar 8(k+2) are exactly representable in JS Number. Keep arrays in Float64Array so both halves of a full 32-bit residue stay numerically exact. Rank is tested before the jet; its value does not depend on translating the holes by an even amount.

```js
function analyze(b, collisions=true) {
 const T=b/6+8|0;
 const A=[],R=[], F=(n,j,m)=>{let v=1;for(let h=0;h<j;h++)v=(Math.imul(v,n-8*h)>>>0)%m;return v};
 const maxK=6;const mods=[];
 for(let k=0;k<=maxK;k++){
   const d=k+2, M=2**(3*d+[0,0,1,1,3,3,4,4,7][d]+1);
   mods.push(M);
   const w=[1,2,2,2,1];
   A.push(Float64Array.from({length:T},(_,i)=>{
      let v=0;
      for(let h=0;h<=2;h++)for(let j=0;j<=4;j++)v+=(h===1?2:1)*w[j]*F(4*i+4*h+j,d,M);
      return v%M;
   }));
   R.push(Float64Array.from({length:T},(_,i)=>8*d*(F(4*i,d-1,M)+F(4*i+4,d-1,M))%M));
 }
 const hit=Array(7).fill(0),best=Array(7).fill(Infinity),examples=Array(7).fill(null), tail=[];
 for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;(8*x-2)*z<=b;z++){
  if(x*z%4)continue;
  for(let e=0;e<2;e++){
   const Z=[e,e+x,e+z,e+x+z], E=[...new Set(Z.map(i=>i>>1))],L=Z.filter(i=>!Z.includes(i^1)).map(i=>i^1);
   if(!collisions&&L.length!==4)continue;
   const rhs=mods.map((_,k)=>A[k][Z[0]]-A[k][Z[1]]-A[k][Z[2]]+A[k][Z[3]]);
   const base=mods.map((_,k)=>E.reduce((acc,j)=>acc+R[k][j*2]-R[k][j*2+1],0));
   for(const mask of (L.length===4?[3,5,6,9,10,12]:L.length===2?[1,2]:[0])){
    const rank=(b-E.length+L.reduce((a,i,j)=>a+((mask>>j&1)?1:-1)*i,0)-8*x*z)/2;
    if(rank<0||rank>b-E.length)continue;
    for(let k=0;k<=maxK;k++){
     const num=base[k]-rhs[k]+L.reduce((acc,i,j)=>acc+((mask>>j&1)?1:-1)*R[k][i],0);
     if(num%mods[k])break;
     hit[k]++;
     const cost=(8*x-2)*z;
     if(cost<best[k]){best[k]=cost;examples[k]=[x,z,e,mask];}
     if(k===maxK)tail.push([x,z,e,mask]);
    }
   }
  }
 }
 return {b,hit,best,examples,tail,numTail:tail.length};
}
const A=analyze(2097152), B=analyze(4194304);
if(A.numTail!==0 || B.numTail!==2 ||
 JSON.stringify(B.tail)!=='[[512,1024,0,10],[512,1024,1,10]]') throw Error("decic scan");
```

## Reject both parity charts at once

Use ordinary centered index i−μ with μ=a+(x+z)/2. At b=2²² we have 8xz=b. Both parities give four touched pair slots and four lone partners, with signed first moment 2x=1024 under mask 10. Thus b−4−2r+1024=b forces r=510.

For every full pair j its positive-orientation cubic contribution is
```
(2j+1−μ)^3 − (2j−μ)^3 = 3(2j+1/2−μ)^2 + 1/4.
```
Summing even over the four touched slots first, this is at least b(b²−1), by the variance of the evenly spaced 2j+1/2. Any individual contribution is below 12b²+1. Removing four terms and reversing 510 terms reduces the lower bound by at most (4+2·510)(12b²+1). The four lone partners can subtract at most 4·769³, since their distance from μ is at most (x+z)/2+1. The resulting lower bound on the physical survivor cubic is greater than b³/2. But the required [centered cubic equation](https://github.com/eliottcassidy2000/math/blob/3061111a3c466571f441b0f731878a9db82d754e/research/gilbreath-four-missing-blocks-quintic-onset-sextic-cutoff.md) is
```
B'_3 = 2xz(x²+z²)+(8xz)/32 < b³/2.
```
These inequalities use only exact integers. Thus every placement for both charts is excluded.

**Archive transfers.** The [Eisenstein quarter fold](https://github.com/eliottcassidy2000/math/commit/6cdf5d39e624856085c6185372f74a9196ff3825) shows that quotienting can remove a coordinate without removing a metric obstruction; here the parity quotient handles integrality, not cubic cost. The [ideal Prouhet common-filler bridge](https://github.com/eliottcassidy2000/math/commit/284f14269cc9069b84539584e758f409880e2cb6) keeps active blocks separate from neutral filler, just as only the four marked slots and named reversals may subtract from the baseline. The [pentagonal sign-rigidity ledger](https://github.com/eliottcassidy2000/math/commit/e10551c923a2424a213bf855d487bc4fc1322010) treats available orientations as discrete; here arbitrary fractional signs are replaced by a quantitatively fixed reversal count.
