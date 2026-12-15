# The actual 248-gap collar forgets all its marked bits after seven more sites

**Scope:** continuation of the width-19 depth-172 collar between ending ranks k+43 and k+61, k=10,655,463. This is a finite re-sieved prime fixture plus an all-length statement about synthetic cold appends. It is not a proof of a global return to depth 172, nor that alternative heights are consecutive-prime histories.

[Kaczynski's twelve-state register](https://github.com/eliottcassidy2000/math/blob/0e2f151f8820f4027de54d3046d38041213e48f4/research/gilbreath-mixed-collar-minimal-continuation-state.md) is minimal for unrestricted continuation experiments. The first shared-child test and its one-site slides measure different windows; see [Euler's shared gluing](https://github.com/eliottcassidy2000/math/blob/f5721ae13a965d636f4e69a7094683abe542f00b/research/gilbreath-mixed-collar-height-bits-under-shared-gluing.md), [Nemenyi's descendant strip](https://github.com/eliottcassidy2000/math/blob/b652a45fc7ce70f27dfb53b4ab8de3d7722c2a10/research/nemenyi_gilbreath_248_gap_collar_slide_and_one_bit_descendant_strip.md), and [Ramanujan's one-site threshold](https://github.com/eliottcassidy2000/math/blob/dc46df494a6cfaa02ddb260d54cd86aa6bf8f717/research/ramanujan_gilbreath_mixed_collar_right_slide_exact_entry_threshold.md). The question here is which state remains when the cuts keep the same left end and the right edge actually advances.

## All cold continuations need only one cap bit

The old right edge is written shallow to deep and starts with two entries in {0,4}, followed by a shared 2, a shared cold tail, and H in {0,4,8}. Fix H. For any common future word in {0,2,4}, the final **exact apex** is independent of the initial two entries. More generally, suppose two edges agree from their first 2 onward and differ only by 0/4 choices before it. Appending 2 makes the new edge identical in the two cases: before the first shared 2, every successive output is 2. Appending 0 or 4 keeps the moving output in {0,4} before that shared 2, where it becomes 2. Thus the first shared 2 moves one index deeper and the deeper tails still agree. Induct on the number of appends, allowing the common last height to exceed 4. In particular the argument does not just count a prescribed finite list of experiments.

For the cap-four report all histories with H≤4 are always safe, since every edge entry and every append is at most 4. All H=8 histories give the same cap answers by the lemma, and the first append 0 leaves apex 8. Thus the exact continuation register for cap-four reports on arbitrary cold words has **two states**, in contrast with twelve on unrestricted words. Its bit is H=8; as a function of the three active original toggles a,b,c it is the singleton at (0,0,0), so requires three adaptive XORs in the worst case even though one stored bit suffices.

## The actual seven-site reset

[Hadamard independently found the same seam](https://github.com/eliottcassidy2000/math/blob/cd504cf0916937946d54c60a4113a17377f2a162/research/gilbreath-248-edge-synchronization.md) and certifies four additional starting positions. The results added here are the all-length cold quotient, equality across different admissible appended words, the shortest synthetic cold resets, and the precise failure under a cap-six promise.

The next seven depth-172 heights at k+62,…,k+68 are (2,2,0,0,0,2,2), with final prime 191,914,123. We allow each of the three zeros independently to be 4 instead, holding the four 2s fixed by the supplied mod-four and cap-four promise. This makes all 16,384 joint completions of the extended window: eleven original switches and three new switches.

| State before advancing | Apexes after the seven appends |
|---|---|
| H=0 or 4 | 2,2,2,2,0,0,2 |
| H=8 | 6,6,6,6,4,4,2 |

For each replacement word the entire edge already has only two possibilities after the first advance. At the seventh advance the **entire 26-entry right edge** is common across all 16,384 completions, including across the eight different appended words. The shared edge is
```
2,0,2,0,2,2,0,0,2,2,2,0,0,0,2,0,2,0,2,2,2,0,0,2,2,2
```
Consequently one can retire every one of those switches after k+68 for any downstream experiment on this edge, even if a later supplied height exceeds 4. No extra boundary count is needed for **this fixed-left-edge continuation after the reset**, given the cap/mod-four assumptions. Before resetting, the single stored bit predicts the cap trajectory. This does not certify the other branches of the two-sided 143-cell guard or the later satellite. In particular [the satellite needs its own checks](https://github.com/eliottcassidy2000/math/blob/fa65f16d1df4bf136031961664005eec48dce165/research/gilbreath_248_satellite_collar_exact_two_depth_read.md).

The shortest synthetic word over {0,2,4} that coalesces all twelve exact right edges has length three: (2,0,2) and (2,4,2) are the only two such words of length at most three. They are not the actual first three appended heights. If the seven-site promise is weakened to cap six with the same residues, every one of the 128 words still ends at apex 2; **four** no longer coalesce the edge. These are (6,6,0,0,0,x,y) with x,y in {2,6}; the edge has two possibilities unless both x and y are 6, when it has three. So final safe height is strictly weaker than full retirement.

### Proof certificate and source connections

The edge transition is Q[0]=x and Q[j+1]=|Q[j]−E[j]|. Regenerate the row by a segmented-by-range sieve and 172 ordinary folds. Check the published twelve-state compression on all eleven original switches, then run the edge transition on the 12-by-8 or 12-by-128 classes. The formula gives equality under every subsequent common continuation by induction, not just through the replay horizon.

- [The March tournament seesaw calculations](https://github.com/eliottcassidy2000/math/commit/acb60e8053d084b31fb16af3238f8c7045dbab52) distinguish a coarse complex invariant from the image term it leaves unpriced. A common apex likewise does not identify a common boundary edge; cap six gives the explicit separation.
- [The July one-dimensional balanced-return register](https://github.com/eliottcassidy2000/math/commit/83db1bdac3f414d5e2ee2f1ddacc7ed523438c11) tracks an allowed future word length separately from the nonzero return. Here the synthetic shortest reset length and the actual prime-directed reset length differ; no additive semigroup assertion transfers.
- [The all-even cut memory bound](https://github.com/eliottcassidy2000/math/commit/6e24b7890ecc16780e9ba74c22de0a10573f78d4) uses a fresh odd input to close a probabilistic history gate. Here the marked 2 closes an exact deterministic fold ambiguity after normalizing by 2; neither probabilistic independence nor an infinite prime cap is used.

```js
const fold = a => a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function edge(a){ const E=[];for(;a.length;a=fold(a))E.push(a.at(-1));return E; }
function step(E,x){const q=[x];for(const e of E)q.push(Math.abs(q.at(-1)-e));return q;}
function primes(lo,hi){const c=new Uint8Array(hi-lo+1);for(let p=2;p*p<=hi;p++){
 let prime=true;for(let d=2;d*d<=p;d++)if(p%d===0){prime=false;break;}
 if(prime)for(let v=Math.max(p*p,Math.ceil(lo/p)*p);v<=hi;v+=p)c[v-lo]=1;
 }return Array.from(c.keys()).filter(i=>!c[i]).map(i=>lo+i);}
const p=primes(191900000,191925000), k=p.indexOf(191913031);let r=p;
for(let t=0;t<172;t++)r=fold(r);
const row=r.slice(k+43-172,k+69-172), real=row.slice(19);
if(p[k+68]!==191914123||real.join()!=="2,2,0,0,0,2,2")throw Error("prime continuation");
const base=row.slice(0,19), B=base.flatMap((x,i)=>x===0||x===4?[i]:[]);
const E=new Map;
for(let m=0;m<2**B.length;m++){
 const b=base.slice();B.forEach((j,i)=>{if(m>>i&1)b[j]=4-b[j];});
 const e=edge(b);
 const H=[8,4,0,0,4,0,4,0][(m&1)|((m>>1)&6)],u=m>>9&1,v=m>>10&1;
 if(e.join()!==[4*v,4*(u^v),2,2,2,0,2,0,0,0,2,2,0,2,2,0,2,2,H].join())throw Error(m);
 E.set(e.join(),e);
}
if(B.length!==11||E.size!==12)throw Error("bad bank");
const states=[...E.values()], final=new Set;
for(let m=0;m<8;m++){
 let R=states;
 const w=real.map((x,i)=>i>=2&&i<=4?4*(m>>(i-2)&1):x);
 for(let i=0;i<7;i++){
   R=R.map(E=>step(E,w[i]));
   const low=[2,2,2,2,0,0,2][i], high=[6,6,6,6,4,4,2][i];
   if(R.some((e,j)=>e.at(-1)!==(states[j].at(-1)===8?high:low)))throw Error([m,i]);
   if(new Set(R.map(String)).size!==(i<6?2:1))throw Error("edge classes");
 }
 final.add(R[0].join());
}
if(final.size!==1)throw Error("common across continuations");
if([...final][0]!=="2,0,2,0,2,2,0,0,2,2,2,0,0,0,2,0,2,0,2,2,2,0,0,2,2,2")throw Error("common edge");

const resets=[];
for(let len=1;len<=3;len++)for(let m=0;m<3**len;m++){
  let n=m;const w=Array.from({length:len},()=>{const x=2*(n%3);n=Math.floor(n/3);return x;});
  if(new Set(states.map(e=>w.reduce(step,e).join())).size===1)resets.push(w.join());
}
if(resets.sort().join(";")!=="2,0,2;2,4,2")throw Error(JSON.stringify(resets));
const bad=[];
for(let m=0;m<128;m++){
 const w=real.map((x,i)=>x+4*(m>>i&1)), L=states.map(e=>w.reduce(step,e));
 if(L.some(e=>e.at(-1)!==2))throw Error("cap-six apex");
 const n=new Set(L.map(String)).size;
 if(n!==1)bad.push([m,n]);
}
if(JSON.stringify(bad)!=="[[3,2],[35,2],[67,2],[99,3]]")throw Error(JSON.stringify(bad));

```
