# Independent physical swaps preserve the cap-14 reset wall

2026-12-16. Fix the deterministic periodic list W in the [original 10/14 wheel replay](https://github.com/eliottcassidy2000/math/blob/888e3c0f9e7709f8951bcd6b026e085d2dcaa026/research/gilbreath-wheel-minimal-gap-extensions-14-24-and-permanent-reset.md), not the newer minimum-bridge-cost tape. Keep the collar 4 and the first 6. Number the 256 letters from zero. A swap of i and i+1 moves only their shared endpoint; there are **43** unequal wheel-legal single swaps away from the first letter. All preserve the full wall trace and terminal reset state. Thirty-two defects disappear from the interior cyclic tape by row 15, but eleven take until row 255.

There are at least **65,536** distinct tapes with that same wall, obtained by toggling any subset of these 16 swaps:
     
    15,33,56,59,82,91,101,118,127,142,164,171,178,195,216,244.
     
Proof: track d_i, the first row at which the i-th single edit agrees everywhere with the original cyclic interior. Until that row its effect is confined to [i−t,i+1] mod 256 at row t. The 16 certified safety intervals [i−d_i,i+1] are pairwise disjoint and avoid zero. So in any combined tape each local update sees at most one active edit, including at the last update before death, and agrees there with its single-edit computation. The marked interior coordinate zero never changes. Neither does the seam/wall ledger it drives. The tapes are distinct because the swapped letter pairs are unequal and disjoint. This is a guaranteed independent bank, not a maximality claim for the entire wall fiber.

There is a different bound if one asks for admissible **prime** labels. The [unmodified tape](https://github.com/eliottcassidy2000/math/blob/b6a9d9d827a3495865da35e34a2278caf96055ce/research/gilbreath-14-gap-wheel-next-primes-and-256-cycle-admissibility-cutoff.md) is fully admissible through 23 gaps counting the initial 4. A single swap at index 13 or 16 extends this to **25** gaps; gap 26 fills the residue bank at 13. In fact 25 is best among all subsets of **disjoint** legal adjacent swaps of the original: only the four legal positions 12,13,15,16 can change any endpoint through depth 26. Their nine disjoint subsets exhaust the possibilities there, and later swaps cannot remove a failed prefix. This is admissibility only, not a prime realization.

## Exact replay

Append this to the first JavaScript block of the pinned original note to use its deterministic W, absrow, and ok.
```js
(()=>{
const A=[W.map(x=>x/2)];for(let j=1;j<=256;j++)A.push(absrow(A[j-1]));
function read(V){
 let h=V.map(x=>x/2), a=4, w=[1,3,5,7], trace=[];
 for(let j=0;j<256;j++) {
   w=w.map(x=>Math.abs(x-a));trace.push(w.join());
   a=Math.abs(a-2*h[0]);h=absrow(h);
 }
 return JSON.stringify([trace,a,h.some(Boolean)]);
}
function moved(I){
 const V=W.slice();for(const i of I)[V[i],V[i+1]]=[V[i+1],V[i]];return V;
}
const E=[23];for(const a of W)E.push(E.at(-1)+a);
const J=[],d={},ref=read(W);
for(let i=1;i<W.length-1;i++){
 if(W[i]===W[i+1]||!ok(E[i]+W[i+1]))continue;
 J.push(i);const V=moved([i]);if(read(V)!==ref)throw Error(i);
 let h=V.map(x=>x/2);
 for(let t=1;t<=256;t++){h=absrow(h);if(h.every((x,j)=>x===A[t][j])){d[i]=t;break;}}
}
if(J.length!==43||J.filter(i=>d[i]<=15).length!==32||
   J.filter(i=>d[i]===255).length!==11)throw Error("deaths");
const I=[15,33,56,59,82,91,101,118,127,142,164,171,178,195,216,244];
let e=0;for(const i of I){if(i-d[i]<=e)throw Error("separation");e=i+1;}
function failure(V) {
 const O=[0,4];for(const a of V)O.push(O.at(-1)+a);
 let b=O.length,q=0;
 for(let p=13;p<=b;p++){
   let prime=true;for(let u=2;u*u<=p;u++)if(p%u===0)prime=false;
   if(!prime)continue;const Z=new Set();
   for(let j=0;j<b;j++){Z.add(O[j]%p);if(Z.size===p){b=j;q=p;break;}}
 }
 return [b,q];
}
const earlySites=J.filter(i=>i+2<=26);
if(earlySites.join()!=="12,13,15,16")throw Error("early");
let peak=0,count=0;for(let b=0;b<16;b++){
 const V=earlySites.filter((_,j)=>b>>j&1);
 if(V.some((i,j)=>j&&i===V[j-1]+1))continue;
 count++;peak=Math.max(peak,failure(moved(V))[0]);
}
if(count!==9||peak!==26||failure(moved([13])).join()!=="26,13"||
   failure(moved([16])).join()!=="26,13")throw Error("prefix");
})();
```

The safe support intervals echo the [first-turn Pascal transport](https://github.com/eliottcassidy2000/math/blob/da1746111fdf65659b9ef683b8d210bde0ade93e/research/gilbreath-cap-three-first-turn-pascal-kernel.md). The two reset notions remain separate, as in [the cap-eight wall machine](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md). The full prime-admissibility test uses the actual offsets, like [the 6/12 alias-spacing CRT test](https://github.com/eliottcassidy2000/math/blob/0ae8570e1762d083f223f6a010c0cd9b3875e663/research/gilbreath-prime-collar-admissibility-and-minimal-alias-spacing.md). No claim about the leading prime-2 wall follows.
