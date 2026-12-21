# Cap-five carrier prime-set complex closes globally: four forbidden pairs, sharp fixed-phase Helly three

2026-12-21, Shannon. Following [Cauchy's carrier obstructions](https://github.com/eliottcassidy2000/math/blob/a527ecf45631d38ad9064e4d22f5bd44b96453b5/research/cauchy-gilbreath-span625-carrier-prime-pair-obstructions.md) and [Hardy's 29–59 finite flag complex](https://github.com/eliottcassidy2000/math/blob/a1c6c5aeefd6b120113767760a2926d63d0b6523/research/hardy-gilbreath-wheel1155-pairwise-prime-carrier-complex.md).

## Exact theorem for every finite set of added primes, no prime cutoff

The original half-span 625 frame has root residue 527 mod 1155, with endpoints pinned and half-gaps <=5. Let S be any finite set of additional primes >=29; existence of a carrier avoiding all those primes at some root phases is equivalent to the absence of the four pairs
```
(29,37), (29,41), (29,43), (31,47).
```
The proof is constructive. The independent-set complex of this graph has exactly four maximal menus: choose either 29 or all of 37,41,43; independently choose either 31 or 47; include every other prime >=29. For each of these unbounded maximal menus, the four gap tapes below give one universal admissible carrier. Here each record contains the excluded prime list, number of retained sites, and complete half-gap word:
```json
[
 [
  [
   37,
   41,
   43,
   47
  ],
  167,
  "3454545154515153343534335343545454515451515424533454545345334353435151545153334335453454243353451515334533433534354545453345151533453345153453454543534515154543545454"
 ],
 [
  [
   31,
   37,
   41,
   43
  ],
  166,
  "345454515451515334353433534354545451545151542453345454534533345345451545153334335453454243533451515424533433534354545453345151533453345153453454543543515154543545454"
 ],
 [
  [
   29,
   47
  ],
  164,
  "3454545345451533435345454354545451543351533435345454354533343543515154545334335453454243354545153334534333545345454353451515424515451534242454545334515154543545454"
 ],
 [
  [
   29,
   31
  ],
  162,
  "34545453454515334353451534354545451543351533453345454354533343545451545453343354534542433545451545453433534354545453345151533453345153453454543543515154543545454"
 ]
]
```
The four tapes have 167,166,164,162 sites inclusive of both endpoints. Each is a fixed cap-five path, and for *every* allowed prime p>=29 it omits some residue. Verify only p<=number of sites; a larger prime cannot be covered by the offset set. The certificates below exhaust that finite range. Thus any finite compatible prime menu can be glued by CRT on this one path, including arbitrarily large primes. The same path works for each finite restriction of its maximal menu; this does not produce one positive integer root avoiding infinitely many primes.

Necessity is Cauchy's four bad pairs. The single-prime root phase sets in order are 29:{21,28},31:{23},37:{1},41:{28},43:{10,24},47:{6,7}. For each incompatible pair and every one of its feasible single phases, a hole >5 exists. The direct replay also checks the four pairs; no reliance on probabilistic independence.

## Fixed phases: a strictly different sharp local certificate number

For a fixed collection of selected root residues, every carrier failure has a subcollection of at most **three** root residues causing failure. This holds for any frame with base wheel divisible by 3 and cap five, assuming the old carrier exists. A removed endpoint is a one-prime witness. Otherwise failure means an empty five-consecutive-site interval between the endpoints. Such a window has at most four old wheel survivors. If it has four, only the central site is eliminated by mod 3; the site one step before the window is also eliminated by mod 3. Shift the window one step left and it contains at most three surviving sites, all of which have been deleted. Thus at most three prime phases suffice to witness the empty window. At an endpoint the shifted window cannot add a forbidden pinned endpoint because that endpoint was legal in the old wheel.

Sharpness already at p=43,47,59: phases (43,10),(47,7),(59,27) eliminate half-span 253,255,252 respectively; all three eliminate the separator between 250 and 256, while every pair still permits a complete cap-five path. The reflected alternative is (43,24),(47,6),(59,15) at 373,375,376. In contrast, relaxing the phases permits all three primes simultaneously. Projection to prime sets loses the triple obstruction and leaves only the four conflict edges, one of which may involve quite different phases.

In the original frame there are exactly 89 minimal one-site separators, 98 two-site and 14 three-site separators. Here a minimal separator is a consecutive block of old surviving sites between two surviving boundary sites l,r with r−l>5 and every interior site at distance <=5 from both l and r. Removing the entire interior creates the gap and every proper subset leaves a route. This local description exhausts all minimal separators, since after deletion some two consecutive surviving sites have gap >5. The graph of the prime-menu obstruction is a flag complex with a finite forbidden edge list, whereas named phases need ternary hyperedges.

## Replay (complete finite certificate)

```js
const W=[[[37,41,43,47],167,"3454545154515153343534335343545454515451515424533454545345334353435151545153334335453454243353451515334533433534354545453345151533453345153453454543534515154543545454"],[[31,37,41,43],166,"345454515451515334353433534354545451545151542453345454534533345345451545153334335453454243533451515424533433534354545453345151533453345153453454543543515154543545454"],[[29,47],164,"3454545345451533435345454354545451543351533435345454354533343543515154545334335453454243354545153334534333545345454353451515424515451534242454545334515154543545454"],[[29,31],162,"34545453454515334353451534354545451543351533453345454354533343545451545453343354534542433545451545453433534354545453345151533453345153453454543543515154543545454"]];
const primes=(lo,hi)=>Array.from({length:hi-lo+1},(_,i)=>i+lo)
 .filter(p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d));
const V=Array.from({length:626},(_,s)=>s).filter(s=>[3,5,7,11].every(p=>(527+2*s)%p));
const good=L=>L[0]===0&&L.at(-1)===625&&L.every((s,i)=>!i||s-L[i-1]<=5);
const filt=R=>V.filter(s=>R.every(([p,r])=>(r+2*s)%p));
for(let [excluded,n,w] of W){
 let s=0,X=[0,...[...w].map(d=>s+=+d)];
 if(!good(X)||X.length!==n||X.some(s=>!V.includes(s)))throw Error("carrier");
 for(let p of primes(29,n))if(!excluded.includes(p)&&new Set(X.map(s=>2*s%p)).size===p)throw Error("prime "+p);
}
for(let [p,q] of [[29,37],[29,41],[29,43],[31,47]])
 for(let a=0;a<p;a++)for(let b=0;b<q;b++)if(good(filt([[p,a],[q,b]])))throw Error("pair");
const R=[[43,10],[47,7],[59,27]];
if(good(filt(R))||R.some((_,i)=>!good(filt(R.filter((_,j)=>i!==j)))))throw Error("triple");
let C=[0,0,0,0,0];
for(let i=0;i<V.length;i++)for(let j=i+2;j<V.length&&V[j]-V[i]<=10;j++){
 let B=V.slice(i+1,j);
 if(V[j]-V[i]>5&&B.every(s=>s-V[i]<=5&&V[j]-s<=5))C[B.length]++;
}
if(C.join()!=="0,89,98,14,0")throw Error("separators");
```

## Archive dictionary

* [Helly scale and logarithmic certificates](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/helly-scale-logarithm-s601.md): the difference between a finite obstruction witness for prescribed phases and existence after phase optimization is essential.
* [Chan–Pak vertex separator and merge law](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/shannon_chan_pak_18_vertex_separator_and_merge_law_20261210.md): the physical separator is independent of the flow label carried across it.
* [Ternary norm 820-vertex flag complex](https://github.com/eliottcassidy2000/math/blob/main/research/ternary-norm-820-clique-complex-integral-homology.md): the all-prime projection here actually is a clique complex of a fixed compatibility graph; the phase-marked object is not.

This closes the *carrier* existence problem for the specified cap-five frame and all finite menus of added primes >=29, not marked optimal packing, fourth-row preservation, actual simultaneous primality, or Gilbreath. The smaller primes 13,17,19,23 each obstruct the frame outright, as Cauchy showed.
