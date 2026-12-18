# An eleven-chunk joint histogram selector for the cap-42 wheel

This compresses [Hadamard's 21-chunk bank](https://github.com/eliottcassidy2000/math/blob/1e1e8d59ff8fde3c7fe4812b8dcf6268a136062a/research/gilbreath-hardy-compact-21-chunk-square-cube-selector.md). It keeps all 32 base-4 and base-8 digit histograms fixed at the sixteen marked positions and gives exactly one representative of each of the 195 classes in the required coset modulo 4095. The histogram values are not promised to match the earlier bank. No claim of global minimality is made.

## Replacing independent switches with a shared four-of-eight choice

In base 64, use the fixed bottom digit 9, eight middle chunks permuting the multiset {48,16,32,43,23,57,25,49}, and a two-chunk cap. For the middle chunks choose any four-element subset E for even positions 2,4,6,8. With total W of the eight chunks, their residue is 64W−63 sum(E) modulo 4095. This is one collective four-of-eight choice rather than seven independent two-slot switches. Put the complement in positions 1,3,5,7, with any multiple of 16 first (discard choices without one). There are 65 eligible subset choices because only five of the seventy four-subsets contain all three reserved multiples of 16.

The allowable caps, listed in low-to-high order and grouped by the sum modulo 63, are:
- 21: (60,24), (56,28), (28,56), (24,60);
- 0: (32,31), (31,32), (4,59);
- 42: (7,35), (3,39).

All nine caps have the same base-4 and base-8 digit counts when written in two chunks; their high chunk is always at least 16, so their genuine leading digit lengths also agree. Since the lower cap position is odd, the cap contributes 64x+y modulo 4095. Allowing several such lifts of the *same* coarse class fills the fine holes left by the collective subset sum. Exact replay gives 65/65 addresses for each coarse class and 585 raw words. Keep the first word at each residue.

## The lowest live chunk can absorb all sixteen carries

The marked offsets, doubled from the two tied cap-42 shapes with ordinary start displacement 150, are 0,2,42,54,68,80,120,144 and 150,152,194,200,222,228,270,294. After adding any one offset to the bottom digit 9, the carry into position 1 is at most 4. Position 1 is 16,32,or 48. Adding this carry changes only the low base-4 and low base-8 digits of the chunk, by a deterministic amount common across the bank. It does not carry into position 2. Thus neither a second fixed suffix chunk nor a fixed leading chunk is needed.

## Wheel coverage is not a realization

The nine surviving starts modulo 4095 are 449,659,1289,1814,2024,2654,3179,3389,4019. Among the 585 raw words there are 33 words reaching those starts. Every one has at least one marked integer divisible by 11 or 17, with all marked integers larger than 17. This is not a claim about other words in the full histogram fiber or other placements of these shapes.

Three archive parallels: the [tournament spine](https://github.com/eliottcassidy2000/abstract-structures/blob/main/atlas/hardy-cross-session-index.md) separates frozen scaffold from free port choices; the [Zeckendorf independence census](https://github.com/eliottcassidy2000/math/blob/5466c209e2ae298bd31deab02b4abd5325ca26dc/05-knowledge/results/zeckendorf_tournament.out) motivates carrying an admissible position subset rather than only its size; and the [actual cap-42 collision](https://github.com/eliottcassidy2000/math/blob/a5b619f5ca08ee9cac8de1edead7dec7da88bc7b/research/weil-gilbreath-actual-prime-sharp-tied-gap-cap-42.md) distinguishes exact shape data from actual consecutive-prime witnesses. The prime-weighted Hardy–Littlewood estimate is still open.

## Exact replay

```js
const H=[0,2,42,54,68,80,120,144,150,152,194,200,222,228,270,294],W=[48,16,32,43,23,57,25,49],S=9,G=[[60,24],[56,28],[28,56],[24,60],[32,31],[31,32],[4,59],[7,35],[3,39]];
const hist=(x,b)=>{ const out=Array(Number(b)).fill(0);for(;x;x/=b)out[Number(x%b)]++;return out.join();};
const R=new Map(), raw=[];let total=0;
for(let mask=0;mask<256;mask++){
 let E=W.filter((_,i)=>mask>>i&1),O=W.filter((_,i)=>!(mask>>i&1));
 const j=O.findIndex(x=>x%16===0);
 if(E.length!==4||j<0)continue;
 O=[O[j],...O.filter((_,i)=>i!==j)];
 for(const g of G){
  const C=[S];for(let i=0;i<4;i++)C.push(O[i],E[i]);C.push(...g);
  if(C.length!==11||C[10]<16)throw ["length",C];
  const n=C.reduceRight((v,x)=>64n*v+BigInt(x),0n),r=Number(n%4095n);
  total++;raw.push([r,n]);if(!R.has(r))R.set(r,n);
 }
}
if(R.size!==195||[...R.keys()].some(r=>r%21!==8))throw ["coset",R.size];
for(const h of H)for(const b of [4n,8n])if(new Set([...R.values()].map(n=>hist(n+BigInt(h),b))).size!==1)throw ["hist",h,b];
const good=[...R.keys()].filter(x=>[3,5,7,13].every(p=>H.every(h=>(x+h)%p!==0))).sort((a,b)=>a-b);
if(good.join()!=="449,659,1289,1814,2024,2654,3179,3389,4019")throw ["wheel",good];
const survivors=raw.filter(([r])=>good.includes(r));
if(total!==585||new Set(raw.map(x=>String(x[1]))).size!==585||survivors.length!==33)throw "size";
for(const [,n] of survivors){
 if(n<=17n||![11n,17n].some(p=>H.some(h=>(n+BigInt(h))%p===0n)))throw "composite";
}
for(const h of H)for(const b of [4n,8n]){
 if(new Set(raw.map(([,n])=>hist(n+BigInt(h),b))).size!==1)throw "raw hist";
}
```
