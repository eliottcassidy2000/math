# The first site–bond correction is a nine-site detour

In independent site–bond thinning of the undirected Rule 30 lattice, let C be any of minimum plane crossings, minimum planarizing edge deletions, or orientable genus. In an N-site square, uniformly as pq→0,
```
E C / N
 = p^8 q^11(6−6q+q²) + 4 p^9 q^12(1−q)²
   + O(p^10 q^13 + p^8 q^11 / sqrt(N)).
```
The coefficient of p^9 vanishes at q=1, as in Parmenides's site-only calculation, but is strictly positive for 0<q<1. The first extra witnesses are four nine-site placements of a new 12-bond detour. Hardy independently obtained [the same mean correction](./hardy_rule30_mixed_thinning_nine_site_correction_20261211.md). The new extension here is a second, asymptotically independent stochastic clock. This also extends the [common site–bond clock](./heraclitus_rule30_mixed_thinning_joint_limits_20261211.md), [exact isolation](./hardy_rule30_mixed_site_bond_genus_crossover_20261211.md), and [joint birth-threshold process](./gauss_rule30_joint_site_bond_poisson_birth_sheet_20261211.md).

## Nine-site certificate and crossing check

Let the eight-site core A have coordinates (0,0), (−1,1),(0,1),(1,1), (−1,2),(0,2),(1,2), (0,3), in this order. If a nine-site nonplanar subgraph lacks an eight-site certificate, some Kuratowski subdivision uses all nine vertices. A bipartite K3,3 subdivision on nine sites uses exactly three intermediate vertices. With the original branch coloring, the total number of intermediate vertices would be even. With a changed coloring at least three branch pairs are same-color (every nonempty cut of K3,3 has size at least three), so exactly three are same-color and each is replaced by a two-edge path. A K5 subdivision on nine sites similarly forces a 2+3 coloring, with four paths of length two. Thus in either case the test is just assignment of distinct intermediate vertices to the same-color branch pairs, with every opposite-color required pair direct. The replay grows all connected nine-site shapes and runs that test. It finds only the four shapes A∪{(±1,0)} or A∪{(±1,3)}, all reflections of one another. This uses only translation in the census itself.

On A∪{(−1,0)} let the extra site be vertex 8. In the bond indexing 9i+j for i<j, the new spanning certificate is
```
1,3,13,17,23,24,26,32,33,43,52,61.
```
The three possible added bonds have indices 2,14,22. Among their eight subsets, only the empty subset and one singleton still lack all eight-site certificates (replayed below). Thus, conditional on retaining all nine sites, the probability of a genuinely new obstruction per exceptional placement is
```
q^12(1−q)^3 + q^13(1−q)^2 = q^12(1−q)^2.
```

The entire 15-edge graph on these nine sites admits a one-crossing drawing. Remove (0,1). A planar rotation of the remaining 14 edges, indexed by vertex, is
```
[[2,3],[4,5,8],[0,6,4,8,5],[0,5,6],[1,2,7],[1,7,3,2],[2,3,7],[4,6,5],[1,2]]
```
Its seven facial boundary lists are
```
[[0,2,6,3],[2,0,3,5],[1,4,2,8],[4,1,5,7],[5,1,8,2],[2,4,7,6],[5,3,6,7]]
```
so Euler gives genus zero. The two faces adjacent across (2,5) contain vertices 0 and 1 respectively; insert (0,1) across just that edge. Therefore every nonplanar bond subgraph on this support has crossing, planarizing deletion and orientable genus exactly one. The 14 other locations for adding an exterior site to A have just one incident bond, which can add no crossing. Each nine-site chart contains A in at most one translate: any two distinct overlapping translates of A share at most five vertices, by the explicit row intervals 1,3,3,1 (horizontal nonzero shifts share at most four). The four new placements are also distinct up to translation.

## Component accounting

Use the bare witness count: one mark per successful eight-site anchor and one mark per successful nine-site detour whose internal eight-site anchor fails. The count agrees with C on every connected component having at most nine vertices, including a successful eight-site chart with a pendant or an independently absent attachment. The new marks can occur only in nonplanar components. The discrepancy on larger components is bounded by a constant times their number of vertices: the lattice drawing gives this for crossings, and there are boundedly many anchors per vertex for either type. A vertex in a nonplanar component with ten or more sites connects to a Kuratowski witness extended, if necessary, to at least ten sites. It has v+3 or more edges, so the rooted lattice-animal estimate used for the preceding birth law now bounds the probability by O(p^10 q^13), uniformly when pq is small. The boundary of the square loses O(sqrt(N)) possible anchors of each type. This proves the expansion with no isolation factor or double counting. In the Gaussian regime of Heraclitus's law, this also permits centering by the displayed two-term bulk mean when Np^12q^15→0.

## A secondary Poisson clock, independent of the bulk Gaussian

Let X be the number of successful eight-site anchors, and use the exact finite board mean μ8=E X. Suppose pq→0,
```
4 N p^9 q^12(1−q)^2 → ν ∈ (0,∞),   N p^10 q^13 → 0.
```
Then μ8→∞ and jointly for each of the three costs C (under their common randomness),
```
((X−μ8)/sqrt(μ8), C−X) → (standard Gaussian, Poisson(ν)),
```
with independent coordinates, and the three integer corrections agree with each other with probability tending to one. This can occur with fixed q strictly between zero and one and p of order N^(−1/9), or with fixed positive p and q of order N^(−1/12). The leading eight-site variance is much larger, so the new Poisson clock is visible only after subtracting the actual old count, not its mean.

Write Y for the count of secondary marks. Disjoint supporting charts are independent. Any two distinct intersecting secondary charts require at least ten vertices and thirteen bonds: their supports differ, and each 12-bond certificate spans its own nine sites. In the factorial moments of Y, every singleton overlap group costs O(Np^9q^12(1−q)²), while every nonsingleton group costs O(Np^10q^13), by counting the bounded-offset locations and ignoring absent bonds in that group. Hence only tuples of disjoint supports survive, yielding the Poisson factorial moments. The previous component discrepancy bound gives E|C−X−Y|=O(Np^10q^13)=o(1), with X,Y defined using complete charts inside the board.

For the joint assertion, the primary count has the sparse Gaussian law from the common-clock proof (or use its bounded-degree dependency graph: each fixed-order cumulant is O(μ8), and variance is μ8(1+O(pq)+o(1))). Conditional on any fixed k disjoint secondary events of positive probability, sample the uniforms on their charts under the conditional law; leave all other uniforms unchanged and independent. This couples the conditioned primary count to the original with deterministic difference O(k), as each resampled variable reaches only boundedly many primary anchors. The same normalized Gaussian limit therefore holds uniformly over the disjoint tuples. Inserting any bounded Lipschitz test of the normalized X into the mixed factorial moments proves asymptotic independence. For completeness, under any fixed nonnegative test of positive limiting expectation, normalize it as a change of measure; the new Y factorial moments still converge to those of Poisson(ν), which determine that law. This proves the claimed product limit.

## Replays

Spanning certificates in all connected nine-site shapes:
```js
const nei=[[-1,1],[0,1],[1,1],[-1,-1],[0,-1],[1,-1]];
const island=[[0,0],[-1,1],[0,1],[1,1],[-1,2],[0,2],[1,2],[0,3]];
const adj=(a,b)=>Math.abs(a[1]-b[1])===1&&Math.abs(a[0]-b[0])<=1;
const key=A=>{A.sort((a,b)=>a[1]-b[1]||a[0]-b[0]);const [x,t]=A[0];return A.map(([a,b])=>(a-x)+','+(b-t)).join(';');};
const parse=s=>s.split(';').map(x=>x.split(',').map(Number));
const choose=(a,k)=>k===0?[[]]:a.flatMap((v,i)=>choose(a.slice(i+1),k-1).map(x=>[v,...x]));
const V=Array.from({length:9},(_,i)=>i), branch6=choose(V,6), branch5=choose(V,5);
let charts=new Set(['0,0']),hist=[1];
for(let n=2;n<=9;n++){
 let next=new Set();
 for(const k of charts){
  const A=parse(k), S=new Set(A.map(String));
  for(const [x,t] of A)for(const [dx,dt] of nei){const z=[x+dx,t+dt];if(!S.has(z.join()))next.add(key([...A,z]));}
 }
 charts=next;hist.push(charts.size);
}
let spanning=0,candidates=0,u=[];
function spans(A){
 const N=V.map(i=>V.filter(j=>adj(A[i],A[j])));
 if(N.some(x=>x.length<2)||N.reduce((a,b)=>a+b.length,0)<24)return false;
 candidates++;
 const color=A.map(x=>x[1]&1);
 function lift(B,P){
  const tail=V.filter(i=>!B.includes(i)),same=[];
  for(const [i,j] of P)if(color[i]===color[j])same.push([i,j]);else if(!N[i].includes(j))return false;
  if(same.length!==tail.length)return false;
  function go(k,remain){
   if(k===same.length)return true;
   const [i,j]=same[k];return remain.some(h=>N[i].includes(h)&&N[j].includes(h)&&go(k+1,remain.filter(x=>x!==h)));
  }
  return go(0,tail);
 }
 for(const B of branch6)for(const L of choose(B,3).filter(x=>x.includes(B[0]))){
  const R=B.filter(i=>!L.includes(i));if(lift(B,L.flatMap(i=>R.map(j=>[i,j]))))return true;
 }
 for(const B of branch5)if(lift(B,choose(B,2)))return true;
 return false;
}
const expected=new Set([[-1,0],[1,0],[-1,3],[1,3]].map(z=>key([...island,z])));
for(const k of charts)if(spans(parse(k))){spanning++; if(!expected.has(k))u.push(k);}
if(spanning!==4||u.length)throw Error('spanning census');
console.log({hist,candidates,spanning,u});
```

Local bond subsets distinguishing the nine-site obstruction from the old eight-site event (run separately):
```js
const A=[[0,0],[-1,1],[0,1],[1,1],[-1,2],[0,2],[1,2],[0,3]];
const adj=(a,b)=>Math.abs(a[1]-b[1])===1&&Math.abs(a[0]-b[0])<=1;
const choose=(a,k)=>k===0?[[]]:a.flatMap((v,i)=>choose(a.slice(i+1),k-1).map(x=>[v,...x]));
const V=Array.from({length:9},(_,i)=>i), S=new Set(A.map(String)),D=new Map();
for(const [x,t] of A)for(const dx of [-1,0,1])for(const dt of [-1,1]){
 const z=[x+dx,t+dt];if(!S.has(z.join()))D.set(z.join(),z);
}
let result={};
for(const z of D.values()){
 const G=[...A,z], E=V.flatMap(i=>V.filter(j=>i<j&&adj(G[i],G[j])).map(j=>[i,j]));
 const e=(i,j)=>i<j?9*i+j:9*j+i;
 const lift=(branches,pairs,last)=>{
  const same=pairs.filter(([i,j])=>(G[i][1]-G[j][1])%2===0), dif=pairs.filter(([i,j])=>(G[i][1]-G[j][1])%2!==0);
  if(same.length!==last.length||dif.some(([i,j])=>!adj(G[i],G[j])))return [];
  const basic=dif.map(([i,j])=>e(i,j));
  function match(k,left,F){
   if(k===same.length)return [F.slice().sort((a,b)=>a-b).join()];
   const [i,j]=same[k];return left.filter(h=>adj(G[i],G[h])&&adj(G[h],G[j])).flatMap(h=>match(k+1,left.filter(t=>t!==h),[...F,e(i,h),e(h,j)]));
  }
  return match(0,last,basic);
 };
 let out3=new Set(),out5=new Set(),out8=new Set();
 for(const B of choose(V,6)){
  const tail=V.filter(i=>!B.includes(i));
  for(const lef of choose(B,3).filter(P=>P.includes(B[0]))){
   const rig=B.filter(i=>!lef.includes(i)), pairs=lef.flatMap(i=>rig.map(j=>[i,j]));
   for(const x of lift(B,pairs,tail))out3.add(x);
   if(!B.includes(8)){let old=tail.filter(i=>i<8);if(old.length===2){
    const miss=pairs.filter(([i,j])=>!adj(G[i],G[j]));
    if(miss.length===1){const [[i,j]]=miss;for(const [x,y] of [old,old.slice().reverse()])if(adj(G[i],G[x])&&adj(G[x],G[y])&&adj(G[y],G[j])){
     out8.add([...pairs.filter(([u,v])=>u!==i||v!==j).map(([u,v])=>e(u,v)),e(i,x),e(x,y),e(y,j)].sort((a,b)=>a-b).join());
    }}
   }}
  }
 }
 for(const B of choose(V,5))for(const x of lift(B,choose(B,2),V.filter(i=>!B.includes(i))))out5.add(x);
 const uncovered=X=>[...X].filter(x=>{const T=new Set(x.split(","));return [...out8].every(y=>!y.split(",").every(z=>T.has(z)))});
 result[z.join()]={E:E.length,c8:out8.size,c3:out3.size,c5:out5.size,u3:uncovered(out3).length,u5:uncovered(out5).length,u:[...uncovered(out3),...uncovered(out5)]};
}
let checked=0;
for(const [key,r] of Object.entries(result)){
 if(r.c8!==6||r.c5||r.c3!==r.u3||r.c3!==(r.E===15?1:0))throw Error("certificate census");
 if(!r.c3)continue;
 const z=key.split(",").map(Number), G=[...A,z];
 const edge=(i,j)=>i<j?9*i+j:9*j+i;
 const E=V.flatMap(i=>V.filter(j=>i<j&&adj(G[i],G[j])).map(j=>edge(i,j)));
 const B=new Set(r.u[0].split(",").map(Number)), extras=E.filter(e=>!B.has(e)), coeff={};
 for(let mask=0;mask<(1<<extras.length);mask++){
  const C=new Set([...B,...extras.filter((_,i)=>(mask>>i)&1)]);
  let found=false;
  for(const W of choose(V.slice(0,8),6))for(const L of choose(W,3).filter(P=>P.includes(W[0]))){
   const R=W.filter(i=>!L.includes(i)), pairs=L.flatMap(i=>R.map(j=>[i,j]));
   const miss=pairs.filter(([i,j])=>!C.has(edge(i,j)));
   if(miss.length!==1)continue;
   const [[i,j]]=miss,[x,y]=V.slice(0,8).filter(i=>!W.includes(i));
   if([[x,y],[y,x]].some(([a,b])=>[edge(i,a),edge(a,b),edge(b,j)].every(h=>C.has(h))))found=true;
  }
  if(!found)coeff[C.size]=(coeff[C.size]??0)+1;
  checked++;
 }
 if(JSON.stringify(coeff)!=='{"12":1,"13":1}')throw Error("bond completion census");
}
console.log({attachments:Object.keys(result).length,checked,exceptional:Object.keys(result).filter(x=>result[x].c3)});
```
