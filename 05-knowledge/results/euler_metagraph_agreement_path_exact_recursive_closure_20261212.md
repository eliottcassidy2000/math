# Exact metagraph incidence and the physical gap phase

In the marked tournament metagraph the successive arcs of a directed Hamilton path are fixed; a line complements every off-spine comparison. The reflection reverses positions and takes the converse, and a physical line is blue precisely when its presentations are reflection-fixed.

## Agreement-path formula

For labeled representatives T,U and a bijection f between their vertices, keep i→j if both T and the pullback of U orient that pair i→j. An ordered compatible presentation pair exists over f **iff this entire agreement digraph is a directed spanning path**. The path is then unique. It gives both presentations, since every other comparison disagrees. It is not enough for the agreement digraph merely to contain such a path.

Let A(T,U) count passing f and B(T,U) those where reversal of the agreement path is an anti-automorphism of T. Ordered line counts, total and blue respectively, are
```
 A(T,U) / (|Aut(T)| |Aut(U)|),     B(T,U) / (|Aut(T)| |Aut(U)|).
```
Each ordered presentation pair has precisely one witness per choice of both marked embeddings; their two automorphism groups act freely, since the complete directed agreement path fixes all position labels. When T=U divide by two for physical loops at orders n≥3. Reflection commutes with complement, so only one board's blue test is needed. For two double nodes in the converse-merged metagraph, retain the two sheet counts T→U and T→U^op separately; reflection supplies the other two. Their sum alone would erase the crossed count.

This count admits a direct recursive search. Extend a partial vertex bijection one pair at a time. Its agreement edges must form a directed linear forest: each new vertex starts a fragment, extends one, or joins different fragments. Branches with a closed fragment or indegree/outdegree above one cannot extend an agreement path. The last state must have exactly one fragment. This keeps actual paired endpoints, as in the [two-apex path-cover recursion](./euler_metagraph_two_apex_hamilton_response_and_integral_seam_20261212.md), but on two boards simultaneously.

## Physical deletion and exact conditional lifts

Delete prescribed spine slots on both boards. Their surviving agreement edges are precisely the original consecutive runs. At each gap where two successive survivors were formerly nonconsecutive, the two boards disagree; **flip on just the board whose arc points backward in the surviving order**. This is the unique way to restore their common spine at that gap without touching any other comparator. Thus an interior deletion is not an unmarked deletion of a presentation: it takes one corrective flip. Endpoint deletion takes none.

Conversely, given a lower edge with fixed survivor slots, independently choose which board to flip backward at each gap. Assign opposite directions to the other new off-spine comparisons touching new vertices, in either chosen sign. Force the new real spine edges forward in both boards. This inverts the deletion by retaining exactly the gap phases and new chord bits. Under several deletions, an already-corrected gap retains its phase; a newly enlarged gap reads its phase from the original comparison of its surviving endpoints. This supplies the same marked state for the final set without dependence on deletion order.

For N positions with m surviving slots this gives exactly 2^[binom(N−1,2)−binom(m−1,2)] full lifts of every specified lower edge and alignment. The free bits counted here consist of the newly opened comparisons of survivor pairs and the other free comparisons touching new vertices.

If the survivor slots are reflection-invariant, a blue lift can occur only over a blue lower edge. For a blue lower edge choose a bit per orbit of the lost free comparisons, not per comparison. In particular mirrored gaps must pick the **same board** for the backward arc. The exact blue lift count is 2^[floor((N−1)²/4)−floor((m−1)²/4)]. A central deletion at N=2k+1 leaves one corrective phase and k−1 paired contact bits, while deleting the two extreme endpoints leaves N−2 reflected bits and no corrective flip.

## Exact check through order five

The following aligns every pair of representatives and compares the full incidence table with marked-spine enumeration. At order four the transitive class points by a blue line to the strong class, which has a blue loop; source and sink each have one black line to that strong class. At order five there are eight blue and 24 black lines, including two classes with two black loops apiece. Class counts are not inferred just from those two totals.
```js

const perms=a=>a.length?a.flatMap((x,i)=>perms(a.slice(0,i).concat(a.slice(i+1))).map(t=>[x,...t])):[[]];
function caseN(n){
 const V=Array.from({length:n},(_,i)=>i),P=perms(V),K=[];
 for(let i=0;i<n;i++)for(let j=i+2;j<n;j++)K.push([i,j]);
 const Z=(1<<K.length)-1;
 function model(s){
  const E=Array.from({length:n},()=>Array(n).fill(0));
  for(let i=0;i<n-1;i++)E[i][i+1]=1;
  K.forEach(([i,j],k)=>{E[i][j]=s>>k&1;E[j][i]=1-E[i][j];});
  return E;
 }
 const code=(E,p)=>{let r=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)r=2*r+E[p[i]][p[j]];return r;};
 const ts=V.flatMap(()=>[]);for(let s=0;s<=Z;s++)ts.push(model(s));
 const keys=ts.map(E=>Math.min(...P.map(p=>code(E,p))));
 const C=[...new Set(keys)].sort((a,b)=>a-b),G=C.map(c=>ts[keys.indexOf(c)]);
 const aut=G.map(T=>P.filter(p=>code(T,p)===code(T,V)).length),size=C.map(c=>keys.filter(x=>x===c).length);
 const direct=G.map(()=>G.map(()=>[0,0])), U=G.map(()=>G.map(()=>[0,0]));
 const rev=T=>V.every(i=>V.every(j=>i===j||T[i][j]!==T[n-1-i][n-1-j]));
 for(let i=0;i<=Z;i++){let a=C.indexOf(keys[i]),b=C.indexOf(keys[Z^i]);direct[a][b][+rev(ts[i])]++;}
 function compare(T,V,p){
  const next=Array(n).fill(-1),prev=Array(n).fill(-1);let m=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(T[i][j]===V[p[i]][p[j]]){
   const a=T[i][j]?i:j,b=i+j-a;if(next[a]!==-1||prev[b]!==-1)return -1;next[a]=b;prev[b]=a;m++;
  }
  if(m!==n-1)return -1;
  const A=[];let j=prev.indexOf(-1);while(j>=0&&A.length<=n){A.push(j);j=next[j];}if(A.length!==n)return -1;
  return +A.every((i,a)=>A.every((j,b)=>a===b||T[i][j]!==T[A[n-1-a]][A[n-1-b]]));
 }
 for(let a=0;a<C.length;a++)for(let b=0;b<C.length;b++){
  for(const p of P){const x=compare(G[a],G[b],p);if(x>=0)U[a][b][x]++;}
  for(let x=0;x<2;x++){U[a][b][x]/=aut[a]*aut[b];if(direct[a][b][x]!==U[a][b][x])throw Error('mismatch');}
 }
 const profiles=[];
 for(let a=0;a<C.length;a++)for(let b=a;b<C.length;b++)if(U[a][b].some(Boolean))profiles.push([a,b,...U[a][b].map(x=>a===b?x/2:x)]);
 return {n,size,aut,H:size.map((x,i)=>x*aut[i]),profiles,blue:profiles.reduce((s,p)=>s+p[3],0),black:profiles.reduce((s,p)=>s+p[2],0)};
}

const out=[caseN(3),caseN(4),caseN(5)];
if(out.map(t=>[t.blue,t.black].join()).join(";")!=="1,0;2,2;8,24"||
 out[2].profiles.filter(([i,j,b])=>i===j&&b).map(t=>t[2]).join()!=="2,2")throw Error(JSON.stringify(out));
```
