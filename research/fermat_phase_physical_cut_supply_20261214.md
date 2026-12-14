# Distinct physical Fermat slots miss the balanced quotient cut

Euler's [nested witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/996352445b37e7f527b6f9fbaa2a0bebfa6b16fc/abstract-concepts/fermat-phase-quotient/nested-cut-staircase.md) attain coefficient 15/4 in the relaxation where binary cuts may be arbitrary. For the same retained bank (21 small-prime slots and 12 large-prime slots), **distinct actual slots require at least 373 additions at 100 errors**; at 200 and 1000 errors the lower bounds are 761 and 3879. These are necessary conditions for a fixed bank recovering the quotient, not decoding constructions or statements about primality or adaptive reads.

The independent [large-prime-only scan](https://github.com/eliottcassidy2000/math/blob/058e43acfcf75ffaf77eb5e6932cc2a4b66d30ac/research/fermat_quotient_distinct_raw_cut_capacity_20261214.md) gives 378 at 100 errors when all added slots must be on that rail. The joint witness below permits added slots on either rail, while charging their actual capacities.

## Four compatible lifts per quotient

Index a large-prime phase by j from 0 to 63, so its quotient is floor(j/4). For j mod 4 = r, use the fixed small-prime phase i_r from (440,145,406,255); then i_r ≡ j mod 4, so every witness is a valid phase in the two-prime CRT product (phase origins are +8 on both factors). The witness graph is the complete 16-partite graph with four lifts per class and 1920 cross-class edges. Each of these phase pairs must differ in at least 2s+1 positions for disjoint radius-s error balls; no constraint is imposed on same-class pairs.

If the slot has b_q ones in quartet q and W=sum b_q, its exact cross-pair separation count is
```
W(64-W) - sum_q b_q(4-b_q)
= 1024 - (W-32)^2 - sum_q b_q(4-b_q).
```
The last two terms record **distinct** losses: global imbalance and splits inside quotient fibers. A small-prime slot repeats its same four-bit pattern in each class and pays 240a(4-a) for a ones, at most 960. The retained large slots pay 11572 in total; the retained small slots pay 5040.

Exact enumeration across the prime fields gives the top distinct unretained slot capacities:
```
capacity   994  992  990  988   986   984   982   980
available   96  128  288  768  1200  2688  5376  7743
```
In particular no unused slot reaches 1024. The 994 cap alone gives m ≥ ceil((3840s−14692)/994), with affine coefficient 1920/497 > 15/4. This is a finite-bank bound, not an asymptotic coding theorem for a fixed finite set of slots. For a tighter lower bound, spend the remaining demand in decreasing capacity order, each slot at most once. At s=100, the first 372 slots pay at most 96·994+128·992+148·990=368920; the remaining demand after retained slots is 369308. Thus they cannot suffice. The old nested lower bound is stronger at s=9,12,20; take the maximum of the witnesses, not a replacement.

## Archive draws and transfer

- [April Paley residue marks](https://github.com/eliottcassidy2000/math/blob/488f69e85c4dd444a12c058b9f98949a059aa1f4/07-reflections/qr-tournament-foundations.md): evaluate the actual residue-labeled data instead of granting arbitrary binary patterns. The tournament-spectrum and closed-walk discussion is not a separation bound.
- [August Lucas-box epoch](https://github.com/eliottcassidy2000/math/blob/2f3b8207b1f24345511016c1a412e6f700c2e78e/01-canon/theorems/THM-3302-gamma-star-floor-profile-closes-at-R64-golden-rate-attained-to-127.md): an algebraically possible global profile need not fit the actual per-row budgets. Here the analogous feasibility test is a histogram of physical cut capacities; a capacity witness still does not construct a decoder.
- [October Sturmian intercept ladder](https://github.com/eliottcassidy2000/math/blob/a13613de0e10774b862d5743e2b1ce872449c6dd/01-canon/theorems/THM-4717-sturmian-circles-of-the-collatz-map-explicit-three-smooth-ladder-golden-circle-and-the-critical-slope.md): retaining the intercept distinguishes realized parity words from arbitrary balanced words. Here the corresponding retained mark is the CRT sheet of each quotient lift, not a Collatz orbit.

Next: use nonuniform cross-pair weights to penalize the most common near-maximal physical cuts. For Erdős #151 the analogous move is to reserve distinct supports by their actual incidence signatures before counting capacity, not to infer a graph repair from this slot count.

## Replay (standard JavaScript; wrap the block in a function)
```js


function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}
const w1=words(2521,1260,1260,A),w2=words(274177,128,64,B),W=[];
for(let i=0;i<w1.length;i++)for(let j=i%4;j<w2.length;j+=4)W.push(w1[i]|w2[j]<<A.length);
if(W.length!==20160||new Set(W).size!==W.length)throw Error("CRT");




const p=274177, sq=new Uint8Array(p);
for(let z=0;z<p;z++)sq[z*z%p]=1;
const rows=Array.from({length:64},(_,j)=>bits(p,128,j+8,sq));
const keep=new Set([...B,133547,135026]);
const hist=Array(1025).fill(0);
let large=0;
for(let k=0;k<p;k++){
 let W=0,penalty=0;
 for(let j=0;j<64;j+=4){
  let b=0;for(let r=0;r<4;r++)b+=rows[j+r][k>>5]>>>(k&31)&1;
  W+=b;penalty+=b*(4-b);
 }
 const score=W*(64-W)-penalty;
 if(keep.has(k))large+=score;else hist[score]++;
}
const I=[440,145,406,255], smallPrime=2521, smallKeep=new Set(A), ss=new Uint8Array(smallPrime);
for(let z=0;z<smallPrime;z++)ss[z*z%smallPrime]=1;
const smallRows=I.map(i=>bits(smallPrime,1260,i+8,ss));
let small=0;
for(let k=0;k<smallPrime;k++){
 const a=smallRows.reduce((v,row)=>v+(row[k>>5]>>>(k&31)&1),0);
 const score=240*a*(4-a);
 if(smallKeep.has(k))small+=score;else hist[score]++;
}
function minneed(s){
 let rem=1920*(2*s+1)-large-small, out=0;
 for(let k=1024;k>=1&&rem>0;k--){
  const v=Math.min(hist[k],Math.ceil(rem/k));out+=v;rem-=v*k;
 }
 return rem>0?null:out;
}
const top=hist.map((v,i)=>[i,v]).filter(x=>x[1]).slice(-8).reverse();
const results=[9,12,20,64,100,200,1000,10000,50000].map(s=>[s,minneed(s)]);
const out={large,small,top,results};
if(large!==11572||small!==5040||top[0].join()!=="994,96"||minneed(100)!==373)throw Error(JSON.stringify(out));
return out;

```
