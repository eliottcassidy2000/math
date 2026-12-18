# The named 31-label reserve has no multiplier symmetry on physical triangles

The [index-279 circulant and inventory census](https://github.com/eliottcassidy2000/math/blob/0a4081977975b4a8967b63d67ea43a961e16a37f/research/tournament-31-named-residual-circulant-two-prime-seam.md) act on distances by the group of order 15. For the **physical** 930-triangle reserve the full vertex relabeling automorphism group is instead exactly the 31 translations. In particular the 26 charge-multiplier orbits of the 378 inventories cannot themselves be used to quotient the physical placement search.

A direct certificate uses only the link of one vertex. A permutation fixing 0 and preserving the reserve must preserve the graph whose edge xy records the triangle 0xy. This is a 6-regular graph on 30 vertices. Its automorphism search has exactly one solution (the identity). The 31 translations act transitively and preserve all triangles by construction. Composing any putative automorphism with a translation makes it fix 0, so the link certificate proves that it was already a translation. This also proves rigidity against arbitrary vertex permutations, not just affine multipliers.

For a separate scale of the asymmetry, reflection x→−x preserves the 15 progression orbits but sends each of the 15 legal orbits to its absent mirror mate. Thus the bank and its reflected copy meet in exactly 465 triangles, all progressions, even though their 15 distance signatures are identical.

```js
const pack=[[[0,1,3],[0,4,12],[0,5,14],[0,6,16],[0,7,18]],[[0,1,5],[0,2,10],[0,3,14],[0,6,18],[0,7,16]],[[0,1,7],[0,2,11],[0,3,15],[0,4,14],[0,5,13]],[[0,1,9],[0,2,5],[0,4,15],[0,6,19],[0,7,17]],[[0,1,11],[0,2,7],[0,3,19],[0,4,13],[0,6,14]],[[0,1,12],[0,2,6],[0,3,13],[0,5,22],[0,7,15]],[[0,1,13],[0,2,22],[0,3,7],[0,5,15],[0,6,23]],[[0,1,14],[0,2,23],[0,3,9],[0,4,20],[0,5,12]],[[0,1,15],[0,2,9],[0,3,21],[0,4,23],[0,5,11]],[[0,1,17],[0,2,27],[0,3,8],[0,7,20],[0,9,19]],[[0,1,21],[0,2,14],[0,3,27],[0,5,23],[0,6,15]],[[0,1,23],[0,2,15],[0,3,20],[0,4,10],[0,5,24]],[[0,1,25],[0,2,19],[0,3,11],[0,4,22],[0,5,21]],[[0,1,27],[0,2,18],[0,3,25],[0,7,21],[0,8,19]],[[0,1,29],[0,4,17],[0,5,25],[0,7,23],[0,9,21]],[[0,1,18],[0,2,28],[0,4,25],[0,7,22],[0,8,20]],[[0,1,19],[0,2,26],[0,3,23],[0,4,21],[0,6,22]],[[0,1,20],[0,2,24],[0,3,26],[0,4,18],[0,6,21]],[[0,1,4],[0,2,12],[0,5,16],[0,6,13],[0,8,17]],[[0,1,6],[0,2,13],[0,3,10],[0,4,16],[0,8,22]],[[0,1,8],[0,2,21],[0,3,16],[0,4,9],[0,6,17]],[[0,1,10],[0,2,8],[0,3,18],[0,4,11],[0,5,17]],[[0,1,26],[0,2,16],[0,3,12],[0,4,24],[0,8,18]]];
function setup(pack){
const n=31,K=(a,b,c)=>[a,b,c].sort((x,y)=>x-y).reduce((z,x)=>z*n+x,0),gone=new Set();
for(const sheet of pack)for(const t of sheet)for(let a=0;a<n;a++)gone.add(K(...t.map(x=>(x+a)%n)));
const E=[],ei=Array.from({length:n},()=>[]),T=[],lists=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ei[i][j]=E.length;E.push([i,j]);lists.push([]);}
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(!gone.has(K(i,j,k))){
const v=[ei[i][j],ei[i][k],ei[j][k]];for(const e of v)lists[e].push(T.length);T.push([i,j,k,v]);}
return {E,T,lists};}
const {T}=setup(pack), N=31;
const link=Array.from({length:N},()=>new Set());
for(const [a,b,c] of T)if(!a){link[b].add(c);link[c].add(b);}
if(link.slice(1).some(S=>S.size!==6))throw Error("degree");
const p=Array(N).fill(-1),used=Array(N).fill(false);
p[0]=0;used[0]=true;let nodes=0,solutions=0;
function rec(m){
 nodes++;
 if(m===N){solutions++;return;}
 let best=-1,cs=null;
 for(let i=1;i<N;i++)if(p[i]<0){
  const v=[];
  for(let j=1;j<N;j++)if(!used[j]&&p.every((w,k)=>
    w<0||link[i].has(k)===link[j].has(w)))v.push(j);
  if(!v.length)return;
  if(cs===null||v.length<cs.length){cs=v;best=i;if(v.length===1)break;}
 }
 for(const j of cs){p[best]=j;used[j]=true;rec(m+1);p[best]=-1;used[j]=false;}
}
rec(1);
if(nodes!==7326||solutions!==1)throw Error("bad link census");
const key=X=>[...X].sort((a,b)=>a-b).join(",");
const S=new Set(T.map(t=>key(t.slice(0,3))));
const shared=T.filter(t=>S.has(key(t.slice(0,3).map(x=>(N-x)%N))));
const dist=x=>Math.min(x,N-x);
if(shared.length!==465||shared.some(([a,b,c])=>
 new Set([dist(b-a),dist(c-a),dist(c-b)]).size===3))
 throw Error("wrong reflection intersection");
```

At each node the replay chooses an unmapped vertex with the fewest compatible remaining images; it checks adjacency and nonadjacency to every mapped vertex. Every automorphism appears in exactly one completed branch. The distinction is named-register gluing: changing the multiplicative distance chart preserves signed inventory information but generally changes the physical triangle choices. No noncyclic placement or distance-five bank is asserted.
