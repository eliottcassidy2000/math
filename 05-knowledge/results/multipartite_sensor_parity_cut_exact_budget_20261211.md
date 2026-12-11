# Exact fixed noisy parity budgets on every complete multipartite panel

2026-12-11 · Heraclitus · PROVED. Extends [Hadamard's complete bipartite result](https://github.com/eliottcassidy2000/math/commit/c8b8debdd2246af6e01df834ef4fe8981ba6f664). All singleton reads are allowed. A two-bit XOR is allowed exactly when the two sensors belong to different parts of a specified partition, and reads may be repeated. There are n≥1 sensors and the largest part has size b. The exact minimum for target Hamming distance d≥2 is
$$
\max\{\lceil(n+1)d/2\rceil,\ bd\}
+\mathbf 1_{\{n=3,\ b=2,\ d\text{ odd}\}}.
$$
At d=1 it is n. This is about fixed pairwise/singleton reads, not adaptive reads or higher parities.

## Bounds and the dominant-part regime

As in Hadamard, interpret each singleton as an edge to an apex and each pair read as its graph edge. The cut of a nonzero input difference has weight equal to its output Hamming weight. Connectivity needs at least n edges and n singleton reads attain it. For d≥2, the n+1 degree tests give the first term, and the independent set of b largest-part sensors gives the second because each query meets it at most once.

If b>ceil(n/2), use just the complete bipartite subpanel between the biggest part and everything else. Hadamard's construction attains bd (if all sensors are in one part, simply use d copies of every singleton). For n≤3 the only non-complete case with any allowed pair and n≥3 is K_{1,2}, with the stated odd correction. For the complete three-bit panel the apex graph K_4 gives distance three, a 4-cycle gives distance two, and stacking them gives the formula. The two-bit and one-bit cases are immediate or are covered by the bipartite result.

## Balanced panels: the split-color construction

Assume b≤ceil(n/2), n≥4. Put s=floor(n/2)+1. Start with Hadamard's cubic graph on left and right slots L_i,R_i (i mod s): the alternating cycle L_i,R_i,L_(i+1) plus the matching R_i L_(i+2). The cycle is 2-edge-connected; the full graph is 3-edge-connected, because a two-edge cycle cut is an interval and the shift-two matching crosses every proper interval. For an even interval, the left- and right-index sets have the same length but start at offsets zero or one, not two; an odd interval cannot be closed under a perfect matching.

Use original parts as colors. We will place them in the two sides so that at most one color splits across sides.

- For odd n, include the apex as a singleton color. The side capacities are s,s. If there is a color of size s, take it as one whole side. Otherwise a sensor color of size s−1, if present, can share a side with the apex. In the remaining case every color has size at most s−2: assign whole colors until the first side fills, splitting at most the last one.
- For even n, first assign sensor colors to abstract capacities s−1,s−1. If a color has size s−1, it is one whole side. Otherwise every color has size at most s−2, and again split at most one.

If a split color occupies x left slots and y right slots, then x+y≤s−2. Use x consecutive left slots for it. Their neighbors on the right lie in a circular interval of length x+2, by the cycle and the shift-two matching. There are at least y right slots outside that interval, so the split color can be placed without creating any disallowed read. All other sensor colors are confined to one side.

For even n, select an edge of the alternating cycle whose endpoints are not already assigned to the split color (or any cycle edge if no color split). Such an edge exists: a vertex cover of the 2s-cycle has size at least s, by its s disjoint edges, whereas the split color uses at most s−2 vertices. Reserve these two endpoints and assign the remaining colors to their designated side. Contract the reserved cycle edge to the apex. Contraction preserves the lower bound on all remaining cuts, deletes exactly one edge, and shortens the original Hamilton cycle to another Hamilton cycle. In the odd case use the apex singleton directly without contraction.

The resulting Hamilton cycle attains the bound at d=2. The resulting cubic or contracted-cubic core has 3s or 3s−1 edges and attains the bound at d=3. Stack only cycles for even d; for odd d≥3 stack one cubic core and (d−3)/2 cycles. Every cut meets the required distance, the rounded degree bound is attained, and the proof handles cases with no exact balanced union of entire parts (for example 3+3+2 at n=8 cannot split into groups of size four without splitting a color).

## Exact replay

The balanced-case constructor below checks all nonzero differences for 552 parameter choices through n=11 (553,496 cut tests).
~~~js
function partitions(n,m=n){
 if(!n)return [[]];let a=[];
 for(let s=Math.min(n,m);s>=1;s--)for(const p of partitions(n-s,s))a.push([s,...p]);
 return a;
}
function balanced(sizes,d){
 const n=sizes.reduce((a,b)=>a+b),odd=n%2, s=Math.floor(n/2)+1, cap=odd?s:s-1;
 const col=sizes.map((_,i)=>i);if(odd){col.push(sizes.length);sizes=[...sizes,1];}
 const L=[],R=[];
 let whole=col.find(i=>sizes[i]===cap);
 if(whole!==undefined){
  for(let i of col)for(let j=0;j<sizes[i];j++)(i===whole?L:R).push(i);
 }else if(odd && (whole=col.find(i=>sizes[i]===s-1))!==undefined){
  for(let i of col)for(let j=0;j<sizes[i];j++)(i===whole||i===sizes.length-1?L:R).push(i);
 }else{
  for(let i of col)for(let j=0;j<sizes[i];j++)(L.length<cap?L:R).push(i);
 }
 const cycle=[],match=[];
 for(let j=0;j<s;j++){cycle.push([j,s+j],[(j+1)%s,s+j]);match.push([(j+2)%s,s+j]);}
 const G=cycle.concat(match),name=Array(2*s).fill(-1),shared=L.find(i=>R.includes(i));
 if(shared!==undefined){
  for(let i=0;i<L.filter(j=>j===shared).length;i++)name[i]=shared;
  const bad=new Set(G.filter(([l,r])=>name[l]===shared).map(([l,r])=>r));
  let rnames=R.filter(j=>j===shared).length;
  for(let i=s;i<2*s&&rnames;i++)if(!bad.has(i)){name[i]=shared;rnames--;}
  if(rnames)throw Error("no space for split part");
 }
 let apex=[];
 if(!odd){
  apex=cycle.find(([l,r])=>name[l]<0&&name[r]<0);
  if(!apex)throw Error("no uncovered cycle edge");
  for(const v of apex)name[v]=sizes.length;
 }
 for(const [offset,S] of [[0,L],[s,R]])for(const i of S)if(i!==shared){
  let j=offset;while(j<offset+s&&name[j]>=0)j++;
  if(j===offset+s)throw Error("side overfilled");name[j]=i;
 }
 if(odd)apex=[name.indexOf(sizes.length-1)];
 const map=[],tag=[];let k=1;
 for(let i=0;i<2*s;i++){map[i]=apex.includes(i)?0:k++;if(map[i])tag[map[i]]=name[i];}
 const g=[];
 function add(edges,t){for(const [x,y] of edges)if(map[x]!==map[y])for(let k=0;k<t;k++)g.push([map[x],map[y]]);}
 add(G,d%2);add(cycle,(d-3*(d%2))/2);
 return {g,tag};
}
let cases=0,tests=0;
for(let n=4;n<=11;n++)for(let p of partitions(n))if(p[0]<=Math.ceil(n/2))for(let d of [2,3,5,8]){
 const {g,tag}=balanced(p,d);
 if(g.length!==Math.ceil((n+1)*d/2)||g.some(([x,y])=>x&&y&&tag[x]===tag[y]))throw Error([p,d,"edges"]);
 for(let S=1;S<1<<n;S++){
  const b=i=>i?(S>>(i-1))&1:0;
  if(g.filter(([x,y])=>b(x)!==b(y)).length<d)throw Error([p,d,S]);
  tests++;
 }
 cases++;
}
console.log({cases,tests});
~~~
