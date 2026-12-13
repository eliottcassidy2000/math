# Equal tournament spectra with an intrinsically readable exterior register

The [wild-sphere construction](https://github.com/eliottcassidy2000/math/commit/39db93ea7014cb93b6e764d0d07cae650092da0d) initially keeps the reference vertex labels. Those labels can be removed from the delivered tournaments. There are nested **unlabelled** tournaments for the round and horned exteriors whose score multisets and directed triangle counts agree exactly at every stage. Their full incidences, in contrast, recover the named register by inspecting which scores are singletons. This concerns an explicit encoding, not a canonical tournament structure on a sphere.

## Stamping an arbitrary ordered code tournament

Let A be the stage's code tournament on N vertices c_1,…,c_N, in a fixed birth order independent of the encoded graph. Between c_j and c_(j+1), put a block which is a regular tournament on 2N+1 new vertices. Direct all arcs involving different blocks or a block and a code vertex by the linear order of the slots. Retain A's arcs between code vertices. There are 2N²−1 vertices in total.

Start from the transitive ordering of the slots before changing code arcs and making the blocks regular. At a code vertex the score has changed by at most N−1, since only code-code arcs can affect it. At a block vertex the final score is the number of later vertices outside the block plus N, independent of both its identity in the block and A. This is the midpoint of the block's old range of 2N+1 scores. Thus each midpoint lies strictly outside the possible score interval of every code vertex. Distinct blocks have distinct midpoints, and adjacent code-score intervals are disjoint and keep their order: consecutive code positions were 2N+2 apart, while both shifts together are at most 2N−2.

Consequently the code vertices are exactly the **singleton score classes**; sorting them by descending score gives the original code order. There are no external vertex names required to read the marked cube register. On two codes with identical labelled scores, the stamped tournaments have identical score multisets, hence identical cyclic triangle counts. The absolute row sums of the changes to the Hermitian skew matrix, relative to the transitive slot order, are O(N); the ambient size is 2N²−1. So the normalized spectral perturbation is O(1/N), and every fixed-size motif profile tends to the transitive one: at most O(N³) arcs change among Θ(N⁴) pairs.

## Keep the entire filtration

Give code vertices stable birth order, appending new ones at each stage (cube vertices and the private triangle ports can be interleaved in that order). Grow every existing regular block from size 2N+1 to size 2N'+1 by adding pairs of vertices. A regular tournament of order 2s+1 embeds in one of order 2s+3: let new u beat s of the old vertices, let new v beat the other s+1, let u→v, and give each old vertex the opposite result against the other new vertex. Every old score goes up by one, and both new vertices have outdegree s+1. Use the same extension in both exteriors. Add new slot blocks between newly appended code vertices. Thus prior tournaments occur as induced subtournaments. Even if only their unlabelled types are delivered, the recovered ordered code at one stage identifies its predecessor by the initial segment of birth order. The disagreement graphs and their maps follow without extra labels.

The wild exterior's permanent loop and the round exterior's eventual contractions now live in a decoded filtration of unlabelled tournaments with **exactly equal** score-and-cyclic-triangle readings at every stage. Unlabelled tournament structure can carry the distinction, while this particular spectrum cannot. This does not say that the whole unlabelled tournaments, their complete eigenvalue lists, or all raw higher-motif counts coincide.

The finite replay first produces equal-score codes of a four-cycle and the same cycle filled by a diagonal, then verifies that their two 199-vertex stamped tournaments have the same score multiset and each recovers its full ordered ten-vertex code.

```js
function gadget(n,edges){
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
 const N=n+E.length, A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>Number(i<j)));
 const pairs=new Set(edges.map(x=>x.join(",")));
 for(let z=0;z<E.length;z++){const [i,j]=E[z],w=n+z;
   A[w][i]=1;A[i][w]=0;
   if(pairs.has(E[z].join(",")))for(const [a,b] of [[i,j],[j,w],[w,i]]){A[a][b]^=1;A[b][a]^=1;}
 }
 const s=A.map(row=>row.reduce((a,b)=>a+b,0));let c=0;
 for(let i=0;i<N;i++)for(let j=i+1;j<N;j++)for(let k=j+1;k<N;k++)if(A[i][j]===A[j][k]&&A[j][k]===A[k][i])c++;
 return {score:s,c3:c,A};
}
function stamp(A){
 const N=A.length,M=2*N+1,Z=N+(N-1)*M,
   pos=Array.from({length:N},(_,j)=>j*(M+1));
 const B=Array.from({length:Z},(_,i)=>Array.from({length:Z},(_,j)=>Number(i<j)));
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)B[pos[i]][pos[j]]=A[i][j];
 for(let g=0;g<N-1;g++)for(let i=0;i<M;i++)for(let j=0;j<M;j++){
  const d=(j-i+M)%M;B[pos[g]+1+i][pos[g]+1+j]=Number(d>0&&d<=N);
 }
 const scores=B.map(r=>r.reduce((a,b)=>a+b,0)), freq=new Map();
 for(const s of scores)freq.set(s,(freq.get(s)??0)+1);
 const read=scores.map((s,i)=>[s,i]).filter(([s])=>freq.get(s)===1).sort((a,b)=>b[0]-a[0]).map(([,i])=>i);
 if(read.join()!==pos.join()||read.some((u,i)=>read.some((v,j)=>B[u][v]!==A[i][j])))throw Error("stamps");
 return {Z,score:scores.sort((a,b)=>a-b)};
}
const C=[[0,1],[1,2],[2,3],[0,3]], A=gadget(4,C), D=gadget(4,[...C,[0,2]]);
const t=stamp(A.A),u=stamp(D.A);
if(t.score.join()!==u.score.join())throw Error("different score multisets");
console.log({vertices:t.Z,codeVertices:A.A.length,exactScores:true});

```
