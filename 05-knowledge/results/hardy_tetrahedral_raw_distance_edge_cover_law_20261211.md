# Matching deficiency is the full fixed-noise cost of paired tetrahedral joins

**Proved.** Let G be any connected bipartite graph with at least three vertices. Use the [paired factor-seam model](hardy_tetrahedral_pair_seams_bipartite_contraction_20261211.md): one variable per edge, k distinct factors at each vertex, and 2k full-support rows, k≥2. Use raw coefficients of degree at most two of the row sum and the known product. Repeating the same coefficient counts as a separate report. Write ν for the maximum matching size and α=|V(G)|−ν for the maximum independent set size, equivalently the minimum edge-cover size. The equality is the usual [Kőnig–Gallai identity](https://ti.inf.ethz.ch/ew/lehre/GT04/lectures/PDF/lecture5f.pdf#page=6).

For every integer d≥2, the exact fixed-bank cost at report distance d is
```
                 ceil(d α / 2).
```
This holds generically, and with the uniform weights (1,2) on A and (1,3) on B when k=2. The lower bound does not require genericity. A graph with just one edge has no unknown, so no reports are needed. The formula is for this marked model, not for arbitrary sum–product inversion.

The result answers the simultaneous augmentation question of the preceding note. Parmenides, Euler and Hadamard study adaptive and fixed report budgets in neighboring one-register or grouped models. This one has **two** palette comparisons in a single raw coefficient, with a coupling prescribed by the original incidence graph.

## Lower bound: charge an independent set across both palettes

Choose a maximum independent set I of the original graph. Each vertex v in I is in an active palette: in a connected star of order≥3 the singleton palette consists of its center, which does not belong to a maximum independent set, and otherwise both palettes are active. There are two distinct pure gluings differing just by permuting the colors of block v. The two have different unordered rows because a different block of the same palette remains fixed. If v is the chosen reference block, this argument simply uses the unnormalized colorings; equivalently it changes every other block of the same palette in normalized coordinates.

At least d reports must change for that pair. A quadratic on x_e and x_f can change only for a v incident to exactly one of e,f. Each of e and f meets I in at most one vertex. Summing over v∈I charges a report at most twice. The total charge is at least dα, proving the lower bound. This replaces the separate minimum-degree bounds for the two palette graphs, which miss matching deficiency.

## Upper bound: cover, wire, project

A maximum matching plus one incident edge for each unmatched vertex gives an edge cover of size α: unmatched vertices cannot be adjacent, so these added edges are distinct. Conversely each edge covers at most one vertex of I, proving its optimality. Put the α chosen variable indices on a circle. Build a multigraph H on those indices with exactly ceil(dα/2) links and every cut of size at least d:

- For even d, take d/2 parallel copies of the cycle. With two vertices use two parallel links as the cycle.
- For odd d≥3, take (d−1)/2 parallel copies of the cycle. Also add the antipodal matching on 2h vertices, or the h+1 edges (i,i+h), 0≤i≤h, on 2h+1 vertices. These extra edges cover every vertex. A cut that crosses at least four cycle edges already meets the distance requirement. Otherwise it is an interval cut. The smaller interval has at most h vertices, and every added edge has cyclic distance h, so at least one added edge crosses. This covers the two-vertex case too.

Each link of H asks for the quadratic between its two variables. Project the H vertices onto their A endpoints to get one comparison multigraph, and onto B endpoints to get the other. In both projections ignore loops. The maps are onto because the bag variables form an edge cover. Every nontrivial projected cut pulls back to a nontrivial cut in H of exactly the same size, so both projected minimum cuts are at least d. The separating weights turn this into report distance d or better. A fixed bank with d=s+2t+1 therefore corrects any s erasures and t corruptions.

## Consequences and an adaptive distinction

- The balanced ring has α=m and the balanced double star has α=2m−2. This recovers both earlier endpoints, including odd distances in the ring.
- At d=1 the exact cost is max(|A|−1,|B|−1) instead. Simultaneous contractions can combine the two registers without first forcing an edge cover to act as one connected set of variable indices. This is a genuine change of invariant at the first erasure, not a continuation of the d≥2 formula.
- With adaptive **erasures only**, the exact worst-case budget for s erasures is max(|A|−1,|B|−1)+s: repeat an erased noiseless query, and the adversary can erase the first s reports. With one **corruption**, the fixed distance-three result is an upper bound, and α+1 is an adaptive lower bound. To see the latter, on any truthful run the prefix before the last report must disagree twice with every different pure assignment. Otherwise the other assignment can explain the prefix using at most one lie, then answer the final report truthfully; the truthful assignment can explain the same transcript by using its lie on the last report. Apply the independent-set charge to the prefix. The exact adaptive one-lie budget on general supports is not claimed.
- All this is raw quadratic decoding of a **single** gluing. Higher-degree probes and mixture marginals are separate questions. For static independent-mask strips, the same proof can transfer only after checking that a physical read on two bags reports both projected comparisons injectively.

## Exact replay

Enumerates all 40,291 connected labeled bipartite supports with parts up to four, excluding the one-edge case. The script constructs edge covers with augmenting paths and independently recovers α by exhaustive independent sets. It checks 6,561,504 actual projected cuts at distances 2 through 7. In 2,497 supports α exceeds the larger part size; 2,708 supports have odd α.

```js
const assert=(ok,why)=>{if(!ok)throw Error(why)};
function cover(a,b,E){
 const adj=Array.from({length:a},()=>[]);
 E.forEach(([i,j],id)=>adj[i].push([j,id]));
 const m=Array(b).fill(-1);
 function aug(i,seen) {
  for(const [j,id] of adj[i])if(!seen.has(j)){
   seen.add(j);if(m[j]<0||aug(E[m[j]][0],seen)){m[j]=id;return true;}
  }return false;
 }
 for(let i=0;i<a;i++)aug(i,new Set());
 const C=m.filter(i=>i>=0),match=C.length, haveA=new Set(C.map(i=>E[i][0]));
 for(let i=0;i<a;i++)if(!haveA.has(i))C.push(adj[i][0][1]);
 for(let j=0;j<b;j++)if(m[j]<0)C.push(E.findIndex(e=>e[1]===j));
 assert(new Set(C).size===a+b-match,'edge cover size');
 return C;
}
function schedule(c,d){
 const H=[];
 for(let j=0;j<Math.floor(d/2);j++)for(let i=0;i<c;i++)H.push([i,(i+1)%c]);
 if(d%2){
  const h=Math.floor(c/2);for(let i=0;i<Math.ceil(c/2);i++)H.push([i,i+h]);
 }return H;
}
let supports=0,cuts=0,strict=0,odd=0;
const pop=x=>{let y=0;for(;x;x&=x-1)y++;return y;};
for(let a=1;a<=4;a++)for(let b=1;b<=4;b++){
 if(a+b<3)continue;
 for(let T=1;T<(1<<(a*b));T++){
  const E=[];for(let u=0;u<a;u++)for(let v=0;v<b;v++)if(T&(1<<(u*b+v)))E.push([u,v]);
  const seen=new Set([0]);let size;do{
   size=seen.size;for(const [u,v] of E)if(seen.has(u)||seen.has(a+v)){seen.add(u);seen.add(a+v);}
  }while(size!==seen.size);
  if(size!==a+b)continue;
  const C=cover(a,b,E),c=C.length;
  assert([0,1].every(j=>new Set(C.map(i=>E[i][j])).size===[a,b][j]),'not a cover');
  let independent=0;
  for(let S=1;S<(1<<(a+b));S++)if(E.every(([u,v])=>!(S&(1<<u))||!(S&(1<<(a+v)))))
   independent=Math.max(independent,pop(S));
  assert(independent===c,'independence witness failed');
  for(let d=2;d<=7;d++){
   const H=schedule(c,d);assert(H.length===Math.ceil(c*d/2),'budget excess');
   let min=Infinity;
   for(let j=0;j<2;j++)for(let S=1;S<(1<<([a,b][j]))-1;S++){
    const t=H.reduce((s,[x,y])=>s+(((S>>E[C[x]][j])^(S>>E[C[y]][j]))&1),0);
    min=Math.min(min,t);cuts++;
   }
   assert(min===d,'wrong minimum distance');
  }
  supports++;if(c>Math.max(a,b))strict++;if(c%2)odd++;
 }
}
console.log({supports,cuts,strict,odd});
```
