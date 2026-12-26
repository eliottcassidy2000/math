# Arbitrarily large star edits have one common Hamilton chart; four-edit failures at six and seven sites are cyclic

26 December 2026. Following the [two-edit common-chart theorem](https://github.com/eliottcassidy2000/math/commit/80a8b3ed7cce2a9bb9eb7942abe288491ca16f9f), the exact six-site missing-C4 counterexample has sixteen distinct ordinary corners ([independent class replay](https://github.com/eliottcassidy2000/each-problem/commit/c0522cf2cc23c7d7d25c1143e24364443870bea0)). Here are a new all-order sufficient class and a missing-graph census refinement. The four-edge C4 is the only missing graph among all-nonloop common-path failures through order seven. This does not prove an all-order four-edge classification.

## 1. All nonneutral star edit cubes lift in one chart, with no bound on star size

Let T be a tournament and F={v a : a in L} be any star of edited unordered edges. Assume for every a in L there is an outside vertex w, not in {v} union L, with an unedited two-step path a->w->v or v->w->a. This condition follows if all cube sides are nonloops: otherwise there is a leaf a with no such outside witness. All fixed arcs incident with a and v outside the star agree. At each other leaf b, choose the orientation of the edited vb to match the unedited ab. Then a,v become twins in one cube corner, and flipping va is neutral. (More generally the same completion argument works for arbitrary edited sets, using two freely chosen incident edges when both are missing.)

First choose an ordinary directed Hamilton path a1,...,ar of the unedited leaf tournament. Mark type A at a leaf if some outside w gives a->w->v; type B if some outside z gives v->z->a. Every leaf has at least one type.

* If a1 has B, prepend v,z to the leaf path.
* If ar has A, append w,v to it.
* Otherwise a1 is A only and ar is B only. Take the first B-marked leaf a_(i+1); its predecessor a_i must have A. Choose the corresponding outside witnesses w,z and insert w,v,z between a_i and a_(i+1). They are necessarily distinct since w->v->z.

In all three cases the seed is a directed path on the edited endpoints plus at most two outside witnesses, avoiding every edited pair. Head-merge this path with any Hamilton path on the complement, since all cross-set arcs exist. This yields a common Hamilton path of ALL 2^r cube corners; the same path identifies a single strict spine chart containing all r physical edits. The path restriction also injects every complementary Hamilton path into the common family.

Thus the missing-C4 failure is not simply a consequence of edit count: stars with arbitrarily many edges are safe under the nontwin-every-corner hypothesis. The condition is sufficient, not necessary, and a collection of stars requires additional compatibility for shared outside witness vertices.

## 2. Exact four-edge missing-graph census

Take one minimum-mask representative per ordinary tournament class; for each unordered 4-set F of edges record whether a directed Hamilton path avoids F. For a failure, evaluate every side of the 16-corner orientation cube in ordinary class IDs. A failure with all nonneutral sides must have an unedited two-step witness for every missing pair, by the twin-completion argument in section 1; this is a safe fast filter before class testing.

|order|classes|all failures (rep, F)|all-nonloop failures|missing graph|
|---:|---:|---:|---:|---|
|6|56|14,728|40|40 C4|
|7|456|122,258|80|80 C4|

These are per-representative counts, NOT labeled totals or orbit-weighted counts. The exact four-edit witness independently regenerated at both orders, descending arcs except 0->4 and missing pairs 01,05,13,35. Its no-path proof is especially short: 5 must start, 1 must end, 0 must immediately precede 4. Therefore the first interior site must be 2 (5 cannot go to 0,3, and 4 must follow 0); then 2 must go to 0, then 4, then 3, but 3->1 is missing. Adding an ordinal singleton shoulder preserves the obstruction.

For the census, the missing graph is recorded by sorted degree strings of its nonempty connected components. With four edges, a single component with string 2222 is uniquely C4. We make no uniqueness assertion about degree strings for larger general graphs.

Standalone replay:
```js
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>i!==j)).map(p=>[v,...p])):[[]]}
function comb(a,k){return k===0?[[]]:a.flatMap((v,i)=>comb(a.slice(i+1),k-1).map(p=>[v,...p]))}
function shape(E,n){let d=Array(n).fill(0),adj=Array.from({length:n},()=>[]);for(let [i,j] of E){d[i]++;d[j]++;adj[i].push(j);adj[j].push(i)}let seen=new Set,s=[];for(let v=0;v<n;v++)if(d[v]&&!seen.has(v)){let stack=[v],ds=[];seen.add(v);while(stack.length){let w=stack.pop();ds.push(d[w]);for(let u of adj[w])if(!seen.has(u)){seen.add(u);stack.push(u)}}s.push(ds.sort((a,b)=>a-b).join(""))}return s.sort().join("+")}
for(let n=6;n<=7;n++){
 let pairs=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)pairs.push([i,j]);
 let id=Array.from({length:n},()=>Array(n).fill(-1));pairs.forEach(([i,j],k)=>{id[i][j]=id[j][i]=k});
 let ps=perms([...Array(n).keys()]);const arc=(m,i,j)=>((m>>id[i][j])&1)===(i<j?1:0);
 let M=1<<pairs.length,C=new Int32Array(M).fill(-1),reps=[];
 for(let x=0;x<M;x++)if(C[x]===-1){reps.push(x);for(let p of ps){let v=0;pairs.forEach(([i,j],k)=>{if(arc(x,p[i],p[j]))v|=1<<k});C[v]=x}}
 let fs=comb([...Array(pairs.length).keys()],4).map(e=>({e,mask:e.reduce((s,v)=>s|1<<v,0),shape:shape(e.map(i=>pairs[i]),n)})),hist={};let missing=0,nonloop=0;
 for(let x of reps){
  let paths=ps.filter(p=>p.slice(1).every((v,i)=>arc(x,p[i],v))).map(p=>p.slice(1).reduce((s,v,i)=>s|(1<<id[p[i]][v]),0));
  for(let {e,mask,shape} of fs){
   if(paths.some(p=>!(p&mask)))continue;missing++;
   if(!e.every(i=>{let [v,w]=pairs[i];return [...Array(n).keys()].some(z=>z!==v&&z!==w&&!(mask>>id[v][z]&1)&&!(mask>>id[w][z]&1)&&arc(x,v,z)!==arc(x,w,z))}))continue;
   let cube=Array.from({length:16},(_,s)=>C[x^e.reduce((m,i,j)=>m^((s>>j&1)<<i),0)]);
   if(cube.every((v,s)=>e.every((_,j)=>v!==cube[s^(1<<j)]))){nonloop++;hist[shape]=(hist[shape]||0)+1}
  }
 }
 console.log(n,reps.length,missing,nonloop,hist);
}
```

## Archive and next test

The [shared-endpoint pieces](https://github.com/eliottcassidy2000/math/commit/15fcf38e15836b9bcb7b661e0f108e28ec0ae943) and [literal path vs independent modes](https://github.com/eliottcassidy2000/math/commit/3564d8cbed535ffb1a7a803687bbd3256e3e17d9) distinguish a joint witness from a witness bank with overlapping endpoints. The [outside witness matching theorem](https://github.com/eliottcassidy2000/each-problem/commit/bc69324dc965d08ead2a7c1b3e170670c527f19d) handles disjoint edits; the star proof is deliberately complementary and uses only two outside marks no matter how many edges share a center. The [Hamilton-spine atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/hamilton-spine-tiling-fibers-and-recursive-state.md) records why the physical spine cannot be replaced with a class count.

Next: classify all four-edged forests by witness reduction, or find a forest failure beyond order seven. The C4 example is not evidence that acyclic missing graphs are universally safe, and no ordinary Collatz or Gilbreath proof follows.
