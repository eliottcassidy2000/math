# No pentagon has two private sites: the locked 32-chart collar

2026-12-22. In the established fully pinched cubic degree-nine reduction, strengthen [the two-site cap](https://github.com/eliottcassidy2000/math/commit/6e64a2f33fd43fa0301c3ecc45535916af94f592) and [four-slack identity](https://github.com/eliottcassidy2000/math/commit/8175d5347bb1d8e192f3ec57d13666bf96fcbab5) to **at most one private site on every pentagon**. The exceptional PPQQQ branch is empty regardless of all other square-cluster contacts. Here private means exactly one pentagon and no square, Q means square-covered. We use the same conservative named-neighbor capacity compiler as [Gauss's third deficit rung](https://github.com/eliottcassidy2000/math/commit/f605ff4c2b98e587f390fecba3526389fdcb0756), but do not assume that the square cluster has few incidences.

## 1. The compulsory two-square subpatch

A pentagon with two private vertices has them adjacent, and all the other vertices Q, by the preceding isolation/reciprocity lemmas. Name its cycle 0–2–4–7–6–0, with 6,7 private. The end Q vertices 0,4 must share with a square respectively the edges 02 and 24, since 6,7 are not square-covered. If a square contains the two edges 02 and 24, its other path between 0 and 4 gives a SECOND pentagon through 6,7, impossible. Therefore at vertex 2 the two squares both use the third edge 23. Cubic degree forces the square paths 2–0–1–3–2 and 2–4–5–3–2. The sites 1 and 5 are distinct, since if they coincided the alternate path 0–1–4 would again make a second pentagon through 6,7. None of 1,3,5 equals a private site or another Q site in this patch, by triangle-freeness and the stated distinct cycles.

The eight-site patch is thus a double ladder with its two endpoints on one rail joined by a three-edge exterior path. Its remaining stubs at 1,5,6,7 are distinct physical edge labels: 1–5 would give a triangle via 3, 6–7 already exists, 1–6 and 5–7 give triangles, 1–7 and 5–6 give squares containing private sites. Their external endpoints can coincide without weakening the argument below. This fixes the entire internal edge list, despite arbitrary additional square and pentagon contacts elsewhere.

## 2. Five bits are forced, not freely guessed

At a private vertex both inward spoke returns must meet the opposite edge of its pentagon. In the notation of the private-site proof, this forces actual parallel matching on the four pentagon edges other than that opposite edge. Two adjacent private vertices have distinct opposite edges. Together they force all five pentagon matchings parallel. Only five of the ten internal sewing bits remain free.

All 32 named charts fail the weak distinct-neighbor capacity. This is enough; no K4 or page filter is needed. For an internal edge site i the four high-face neighbors are fully named. The sets L and R of known ordinary low closers and forced novel returns are disjoint from one another (and from the high-face set). Thus |R|<=5−|L| is necessary, even if some unmarked low arms could absorb a return. New exterior incidences never undo an internal named adjacency.

Here is a standalone exact replay. Stub leaves only distinguish labels; no condition at a stub's outside endpoint is used.
```js
const E=[[0,1],[2,3],[4,5],[0,2],[1,3],[2,4],[3,5],
         [0,6],[6,7],[4,7],[1,8],[5,9],[6,10],[7,11]];
const cycle=[0,2,4,7,6],m=10;
const A=Array.from({length:12},()=>[]);
E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
const H=E.map(([u,v],i)=>new Set([...A[u],...A[v]].filter(j=>j!==i)));
const fail={};let seen=0;
for(let mask=0;mask<1024;mask++){
 let M=[],O=[],L=E.map(()=>new Set),R=E.map(()=>new Set);
 for(let i=0;i<m;i++){
  let[u,v]=E[i],p=A[u].filter(x=>x!==i),q=A[v].filter(x=>x!==i);
  M[i]={};O[i]={};
  for(let j=0;j<2;j++){
   let a=p[j],b=q[j^((mask>>i)&1)],c=q[j^1^((mask>>i)&1)];
   M[i][a]=b;M[i][b]=a;O[i][a]=c;O[i][c]=a;
   L[a].add(b);L[b].add(a)
  }
 }
 const ec=cycle.map((u,j)=>E.findIndex(e=>e.includes(u)&&e.includes(cycle[(j+1)%5])));
 if(ec.some((e,j)=>M[e][ec[(j+4)%5]]!==ec[(j+1)%5]))continue;
 seen++;
 for(let i=0;i<E.length;i++)for(let v of H[i]){
  let f=O[v]?.[i],x=M[f]?.[v];
  if(x===undefined||x===i||H[i].has(x)||L[i].has(x))continue;
  R[i].add(x);R[x].add(i)
 }
 let j=R.findIndex((r,i)=>i<m&&r.size>5-L[i].size);
 if(j<0)throw Error('surviving locked phase');
 fail[j]=(fail[j]||0)+1;
}
if(seen!==32||JSON.stringify(fail)!=='{"0":16,"1":8,"2":4,"3":4}')throw Error('census');
console.log(seen,fail);
```
For comparison the unrestricted ten-bit patch has two weak-capacity survivors, one K4-free, zero page-cap survivors. The locked branch excludes them without relying on any page calculation.

## 3. Stronger global ledger

A=0 in the established four-slack identity. In particular P=T−B<=T, and 2delta=4T+(D+I−4c)+D+B+(Y−R). By Gauss's D+I>=5c,
```
2delta >= 4T+c+D,
N <= 2S+3T-ceil((c+D)/2).
```
This improves the previous non-tight count term b by using the full square-volume deficit D. The local ternary mask bank now has 52 necessary words (17 with no private site; 35 with one). Every possible equality in the improved bound requires B=0 and R=Y as well as D+I=5c, up to integer rounding.

Archive mechanisms: [March S205 parallel/perpendicular metagraph fiber synthesis](https://github.com/eliottcassidy2000/math/commit/6cd1da2032bbfcca130f8b567b6e5c742df8c0e3) motivates retaining the named parallel bit rather than just a cycle count; [fixed-path tournament tiling two-step memory defect](https://github.com/eliottcassidy2000/math/commit/b6c1d79f48b040e9d643733c23843713689420e5) provides a prior example of known one-step matching not enough without literal two-step composition; [October THM-4564 coupled Collatz tape lockstep](https://github.com/eliottcassidy2000/math/commit/9dc16269ce6c9b19c300e09102554db540e840ba) suggests intersecting the two four-edge phase locks, here forcing all five cycle bits.

Scope remains the fully pinched cubic regime of a reduced degree-nine counterexample, not general #151.

## Qualification after the independent singleton audit

Littlewood's blanket singleton-square exclusion was corrected in [be01917](https://github.com/eliottcassidy2000/math/commit/be01917e6ec660a7f09411ad68a41e9165fdc168): the remaining singleton can have multiple edge-only pentagon contacts. The 32-chart double-private exclusion above is independent of this issue and stands unchanged. For now use the unconditional cluster cost D+I>=4c from Shannon, giving 2delta>=4T+D and N<=2S+3T-ceil(D/2). The stronger displayed bound involving c requires the higher cluster charges on singleton clusters as well; until those are separately proved, subtract the appropriate singleton contribution (c_1 for D+I>=5c-c_1). The previous A<=D proof can also be repaired without the blanket singleton claim: A=0 now follows directly from this collar. The 52-word local bank is unchanged.
