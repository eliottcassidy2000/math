# The first nonorientable complete tournament surface has thirteen vertices

**Proved, with finite exact exclusion at order nine.** A closed triangulated surface whose one-skeleton is complete, all of whose **selected** faces are directed triangles in a single tournament, can be nonorientable. The minimum such order is 13; the example has nonorientable genus 15. This extends the [full-face classification](https://github.com/eliottcassidy2000/each-problem/commit/27c4a072402eaf96ec7b924dcf518eb87ded1887) without changing it: unselected directed triangles are not considered faces.

## Four orbit certificate

Use vertices Z/13, with u→v if v−u is in D={2,4,5,6,10,12}. Take every translate of the four unordered triples
```
{0,1,2}, {0,2,7}, {0,3,6}, {0,4,8}.
```
They are cyclic in that tournament; written around the directed cycles they are (0,2,1), (0,2,7), (0,6,3), (0,4,8). All four translation orbits are free and disjoint (their unsigned edge-length multisets differ). Those multisets are (1,1,2), (2,5,6), (3,3,6), and (4,4,5), so each unsigned length 1,…,6 occurs twice. Translation is free and transitive on edges of any given length. Every named edge thus lies in exactly two faces.

The link at 0 is the twelve-cycle
```
1,2,7,10,3,6,8,4,9,5,11,12,1.
```
Translation gives the same circle at each vertex. This is a connected closed surface, not merely a two-face-per-edge pseudomanifold. Its Euler characteristic is 13−78+52=−13. An orientable closed surface has even Euler characteristic, so this one is the connected sum of fifteen projective planes. As an independent orbit check, enumerating all 64 cyclic orientations and their four-orbit selections (2,240 cases) found 12 selections with every edge in exactly two faces, of which eight had the circular link. These are labeled cyclic choices, not eight unmarked isomorphism classes.

## Why 13 is minimal

Every link in this model is bipartite between in- and out-neighbors and must be a single circle using all other vertices. The shores have equal size, so the tournament is regular and the order odd. At 3 and 5 the number of directed triangles is too small to give two faces per edge. At 7 the number is exactly sufficient, so all cyclic faces would be required, and the full-face classification gives only the orientable Paley torus. At 11 the required face count 2 binom(11,2)/3 is not an integer.

At order 9, fix the four out-neighbors of vertex 0 to be sites 1,2,3,4 (possible by relabeling). Exactly 46,144 regular labeled orientations satisfy this choice; 7,488 have at least two cyclic faces on every edge. Exactly 1,728 of these allow a subset using every edge twice, but none of those subsets has all links connected. Thus the two-face criterion alone would have admitted false witnesses. For example, the array of out-neighbor bitmasks (30,464,418,326,172,75,149,297,113) allows deleting the cyclic triples 017,028,145,256,348,367, but links at 0,2,8 then split into two four-cycles each.

Here is a complete replay of the exclusion. For each orientation the face bitmask counts deleted cyclic triples (there are 30 candidates), and each exact-cover state records the residual number of deletions required at every edge. Any solution must use an eligible face through an edge with positive residual. The connected component test uses all eight sites in each link.
```js
const n=9, D=Array(n).fill(0), r=Array(n).fill(4), all=(1<<n)-1;
const pc=new Uint8Array(1<<n);
for(let x=1;x<=all;x++)pc[x]=pc[x>>1]+(x&1);
const sub=Array.from({length:n},(_,i)=>{
 const p=Array.from({length:n},()=>[]), m=all^((1<<(i+1))-1);
 for(let s=m;;s=(s-1)&m){p[pc[s]].push(s);if(!s)break}
 return p;
});
const E=Array.from({length:n},()=>[]);let k=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E[i][j]=E[j][i]=k++;
const totals=[0,0,0,0];
function inspect(A){
 totals[0]++;
 const T=[], F=[], by=Array.from({length:k},()=>[]);
 for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)for(let c=b+1;c<n;c++){
  const s=(A[a]>>b)&1;
  if(s!==((A[b]>>c)&1)||s!==((A[c]>>a)&1))continue;
  const edges=[E[a][b],E[a][c],E[b][c]];
  for(const e of edges)by[e].push(T.length);
  T.push(edges);F.push([a,b,c]);
 }
 if(by.some(x=>x.length<2))return;
 totals[1]++;const d=by.map(x=>x.length-2), seen=new Set;
 let hasCover=false;
 function circle(mask){
  hasCover=true;const L=Array.from({length:n},()=>new Int32Array(n));
  for(let i=0;i<F.length;i++)if(!(mask>>i&1)){
   const [a,b,c]=F[i];
   for(const [v,x,y] of [[a,b,c],[b,a,c],[c,a,b]]){
    L[v][x]|=1<<y;L[v][y]|=1<<x;
   }
  }
  for(let v=0;v<n;v++){
   let q=v===0?2:1,p=0;
   while(q!==p){p=q;for(let j=0;j<n;j++)if(q>>j&1)q|=L[v][j]}
   if(pc[q]!==8)return false;
  }
  return true;
 }
 function choose(mask,left){
  if(seen.has(mask))return false;seen.add(mask);
  if(!left)return circle(mask);
  let best=null;
  for(let e=0;e<k;e++)if(d[e]){
   const B=by[e].filter(i=>!(mask>>i&1)&&T[i].every(f=>d[f]>0));
   if(B.length<d[e])return false;
   if(!best||B.length<best.length)best=B;
  }
  for(const i of best){
   for(const e of T[i])d[e]--;
   const yes=choose(mask|(1<<i),left-3);
   for(const e of T[i])d[e]++;
   if(yes)return true;
  }
  return false;
 }
 const surf=choose(0,d.reduce((a,b)=>a+b,0));
 totals[2]+=Number(hasCover);totals[3]+=Number(surf);
}
function generate(i){
 if(i===n){inspect(D);return}
 const m=all^((1<<(i+1))-1);
 for(const s of i===0?[30]:sub[i][r[i]]){
  D[i]=(D[i]&~m)|s;let ok=true;
  for(let j=i+1;j<n;j++){
   const a=1-(s>>j&1); r[j]-=a; D[j]=(D[j]&~(1<<i))|(a<<i);
   if(r[j]<0||r[j]>n-i-2)ok=false;
  }
  if(ok)generate(i+1);
  for(let j=i+1;j<n;j++)r[j]+=1-(s>>j&1);
 }
}
generate(0);
console.log(totals); // [46144,7488,1728,0]
```

Archive connections: the [3→5 Möbius band](https://github.com/eliottcassidy2000/math/blob/77201255067c0c01c93e956d2e57c62fa490b8ab/research/tournament-cyclic-face-refinement-homology-and-three-to-five.md) already shows nonorientability with boundary but its odd boundary cannot be capped by a tournament cone; the [cyclic-page constraint](https://github.com/eliottcassidy2000/math/blob/77201255067c0c01c93e956d2e57c62fa490b8ab/research/erdos600-cyclic-surface-pages-exact-odd-vertex-join.md) keeps the actual marked even links; the [Petersen projective quotient](https://github.com/eliottcassidy2000/math/blob/38dbdb8cd157573346fd56655e5669ed40483403/research/platonic-flat-grid-refinement-and-petersen-curvature-defects.md) is another literal nonorientable gluing, but does not meet the complete tournament-face constraint.
