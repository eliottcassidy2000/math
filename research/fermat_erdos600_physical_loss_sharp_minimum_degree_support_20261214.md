# The physical Catalan loss can force more non-tight edges than the shore's minimum degree

**Exact result in the flexible marked chart.** At four centers and cap two use [the completed physical table](https://github.com/eliottcassidy2000/math/commit/b11122817b5d97ed406f7209375038cd945669ce), with prices scaled by five: (0,8,11,14,12). Over connected simple triangle-free shores of minimum degree d≥1 and all prescribed mass residues, the maximum possible support of a sparsest cheapest assignment is
```
h(d) = ceil(7d/4) − 1 .
```
Our examples have just one prescribed total, not multiple quota rows. This does not contradict the one-port scalar decoder result: the constructed shore contains cycle constraints. The optimized quantity is actual marked chart loss, not the raw total edge maximum for a nonregular shore, whose relaxed baseline can vary with the width distribution. The unrestricted #600 reduction is not supplied.

## General ratio theorem and sharp construction

More generally, take an odd modulus M and any common price table with zero at zero and positive prices elsewhere. Let a=min positive price, b=max price, and assume 1<b/a<2. Choose residues u,W with prices a,b respectively and u a unit. The sharp worst sparsest-optimal support is h=ceil(db/a)−1. This applies to the table above with u=1, W=3. For the upper bound, giving all mass to a vertex of degree d has cost at most db on any graph. If the minimum is db, that assignment already uses d≤h edges. If it is strictly smaller, positivity implies support <db/a, hence at most h.

For sharpness with d≥2, make a complete bipartite shore K_(d,N) with N>h and N−d congruent to W/u mod M. Call its N-side the right side. Give h distinct right vertices one extra bridge apiece to the same vertex of a separate odd core: a C5 blown up with q=h+1 clones per vertex and complete links between neighboring classes. No triangle is created, and the minimum degree of the whole shore is d (take N>d if needed). The target assignment labels the d-side by −u, the N-side by u, and the core by zero. Its mass residue is W, and its h bridges are the only non-tight edges, all priced a.

Every cheapest candidate costs at most ha<db, so its support is at most h. The core stays connected after deletion of these edges, because each adjacent K_(q,q) has edge-connectivity q. A transversal odd cycle survives: taking a random one clone per class hits each deleted edge with probability 1/q², so the union bound is at most h/q²<1. The remaining connected odd core forces all its vertex labels to zero (2 is invertible mod M).

All d left labels coincide: if two were different, then each of the N right vertices would be incident to some non-tight left edge, contradicting N>h. Write the common left label as −t. If t≠0, every bridged right vertex costs at least one non-tight edge: either its label is t and its bridge is non-tight, or some internal edge is non-tight (in fact all d are). Thus the support is at least h and the price is at least ha. If t=0, every nonzero right vertex costs at least d edges. Since h<2d there can be only one such vertex, and it must have label W, costing at least db, which is impossible. This proves optimality and the support claim. For d=1 a single edge realizes support one. For the Catalan table, d≥2 also forces the unique cheapest residue assignment in this construction: all guarded vertices must use their bridge rather than consume d edges, and the table's unique cheapest nonzero label is 1.

## A small physical witness at d=2

On ten vertices take a theta shore with two length-two paths and three length-three paths, each internally disjoint between the same endpoints. Give both endpoints label 2 and all other vertices label 3. The mass is 3 mod 5 and exactly the three middle edges of the odd-length paths have label 1, cost 24/5.

Any assignment with at most two non-tight edges has cost at least 28/5. If endpoints differ, both length-two paths need a non-tight edge, so all length-three paths are tight, the endpoints are opposite, and their interiors contribute zero mass. The two short-path middle labels must then agree and sum to 3, which gives edge label 3 on both non-tight edges. If endpoints agree and are nonzero, all three odd-length paths need a non-tight edge. If endpoints are both zero, an affected path needs at least two non-tight edges. On a short path its single interior label is the mass 3. On a long path with two non-tight edges either exactly one interior label is nonzero (and then it equals 3), or the two interior labels cancel and cannot carry mass 3. In the legal two-edge cases the cost is 28/5. Thus a sparsest feasible solution uses two edges, but every cheapest solution uses three. This is an exact physical-table contrast to the synthetic least-residue example.

## Exact verification

After the structural reduction, the complete finite DP over t, right labels, mass and support verifies the sharp family for d=2,…,40 (38,562 transitions). It does not replace either core argument.

```js
const L=[0,8,11,14,12], mod=x=>(x%5+5)%5;
let states=0;
for(let d=2;d<=40;d++){
 const h=Math.ceil(7*d/4)-1;let n=h+1;while(mod(n-d)!==3)n++;
 let best=Infinity,opts=[];
 for(let t=0;t<5;t++){
  let old=Array.from({length:h+1},()=>Array(5).fill(Infinity));old[0][mod(-d*t)]=0;
  for(let i=0;i<n;i++){
   const tab=Array.from({length:h+1},()=>Array(5).fill(Infinity));
   for(let s=0;s<=h;s++)for(let a=0;a<5;a++)if(Number.isFinite(old[s][a]))for(let x=0;x<5;x++){
    const b=mod(x-t),extra=d*Number(b!==0)+Number(i<h&&x!==0);
    if(s+extra>h)continue;
    const u=mod(a+x),f=old[s][a]+d*L[b]+(i<h?L[x]:0);
    tab[s+extra][u]=Math.min(tab[s+extra][u],f);states++;
   }
   old=tab;
  }
  for(let s=0;s<=h;s++)if(old[s][3]<=best&&Number.isFinite(old[s][3])){
   if(old[s][3]<best){best=old[s][3];opts=[];}opts.push([t,s]);
  }
 }
 if(best!==8*h||JSON.stringify(opts)!==JSON.stringify([[1,h]]))throw Error([d,h,best,opts]);
}
console.log(states);
```
