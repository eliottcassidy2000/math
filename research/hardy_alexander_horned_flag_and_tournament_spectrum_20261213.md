# Where Alexander's horned sphere enters the tournament spectrum

The archive's [information geometry of tournaments](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/07-reflections/information-geometry-of-tournaments.md) organizes the transitive-to-intransitive range by score data, Hamiltonian counts and flip connectivity. A different archive lane [distinguishes the directed flag carrier](https://github.com/eliottcassidy2000/math/blob/b90d2b12c82379b7b612c1eabcc82c15a3d53a89/05-knowledge/results/session34_gauge_representations_20261023/vertex/vertex_simplices_associator_bridge.md#4-simplicial-boundary-is-not-vertex-jacobi) from the full simplex. The two exact separations below distinguish (1) the allocation of transitive faces, and (2) the way that very same face complex sits in space. Neither separation identifies nontransitivity with wildness. No Euclidean or isotopy data are presumed to be canonical for a tournament.

## A single flip can keep the counts and destroy the sphere

Write F(T) for the abstract directed flag complex: a subset is a face exactly when its induced tournament is transitive. A transitive tournament gives a simplex; a directed triangle gives an unfilled 3-cycle. These are endpoints, not a monotonicity theorem.

Use the default arrow i→j for i<j on 0,…,4. Reverse 04 and 13, obtaining T. The transitive triples are exactly
`012, 013, 023, 124, 134, 234.`
There are no transitive quadruples. These six filled faces are the boundary of a triangular bipyramid, with equator 123 and poles 0 and 4. The complete edge skeleton adds just the edge 04 joining the poles. Thus F(T) is a sphere with an extra interval joining two points; it is homotopy equivalent to S²∨S¹.

Now also reverse 01. The only face edit is to remove 013 and add 014. The sorted out-degrees remain (1,2,2,2,3), and the face vector remains (5,10,6); both tournaments have four cyclic triangles. But the new complex collapses by deleting these free edge/face pairs in order:
`(03,023), (02,012), (01,014), (12,124), (13,134), (23,234).`
It leaves the star centered at 4. So this single flip at a fixed score and triangle-count level destroys both the sphere and the loop. The H counts here are 15 and 13, so they do distinguish this particular pair.

Even requiring equal H does not suffice. At order six, reverse respectively {04,05,13} and {03,04,05,14} from the same default order. Both have scores (1,2,3,3,3,3), 33 Hamiltonian paths and face vector (6,15,13,3). Their F₂ Betti vectors in dimensions 0–3 are (1,1,1,0) and (1,0,0,0). The replay enumerates all labelled orders 3–5 and finds no Betti collision there with all three of those data fixed. This statement concerns directed flag homology, not graph path homology or homology of the arc-flip metagraph.

## Fix every face and change the ambient topology

Keep the first five-vertex T exactly. Embed its bipyramid sphere as the round S², or carry that same labelled triangulation to [Alexander's horned sphere](https://pmc.ncbi.nlm.nih.gov/articles/PMC1085500/) by a homeomorphism from the abstract sphere. Realize the extra edge 04 by an arc on the interior side. For the round model one can take an unknotted arc. For the horned model choose the two pole images in an ordinary locally flat patch of the original surface; the extra arc may run into the interior in that patch. The arc is disjoint from the sphere except at its endpoints, so these are embeddings of the **entire same F(T)**. Their distinguished exterior components are exactly the two sphere exteriors.

The round exterior is simply connected. Alexander's exterior has nontrivial fundamental group, and [Alexander duality](https://pi.math.cornell.edu/~hatcher/AT/ATch3.pdf#page=71) shows both sphere exteriors have H₁=0: the first homology of the whole disconnected complement is reduced H¹(S²)=0, hence each component's first homology is zero. The nontrivial group on the wild side therefore has trivial abelianization. Alexander duality also gives the same integral homology of the *full* complements of the two embedded F(T)'s, with H₁=Z and two components. This is not a difference an intrinsic Betti number, score, Hamiltonian count or abelian complement read can detect.

The finite-to-infinite distinction is literal. Let U be the selected exterior of the embedded sphere, fix a basepoint, and take nested open subsets exhausting U (use the basepoint component of the points at distance >1/j from the sphere, once nonempty). The fundamental groups form a direct system. Every loop and every disk homotopy has compact image in U, so the direct limit is π₁(U). It is not enough to record the ranks of those groups or their abelianizations: the maps tell which loops survive. This specifies the extra data to retain in a multiscale analogue; it does not assert that a combinatorial tournament tower without an embedding produces wildness.

A small independent algebraic model shows why retaining the maps matters. Let each stage have 2^j free generators and send each generator to the commutator of its two named children. The maps are injective: the child pairs occupy disjoint free factors, and each commutator has infinite order in its factor. The limit is nontrivial, but every generator becomes a commutator one stage later, so its abelianization vanishes. Using trivial bonding maps instead gives trivial limit with the same stage groups. This is a model of the information loss, **not** a presentation of Alexander's exterior group.

## Replay (Node)

```js
function invariant(n, mask) {
 const A=Array.from({length:n},()=>Array(n).fill(false));let e=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++,e++)
   if(mask>>e&1) A[v][u]=true; else A[u][v]=true;
 const faces=Array.from({length:n},()=>[]);
 for(let s=1;s<1<<n;s++){
   const V=Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1);
   const scores=new Set(V.map(i=>V.filter(j=>A[i][j]).length));
   if(scores.size===V.length)faces[V.length-1].push(s);
 }
 function boundaryRank(k){
   if(k<1||k>=n)return 0;
   const B=new Map();
   for(const s of faces[k]){
     let z=0n;
     for(let i=0;i<faces[k-1].length;i++)if((s&faces[k-1][i])===faces[k-1][i])z^=1n<<BigInt(i);
     while(z){const p=z.toString(2).length-1;if(B.has(p))z^=B.get(p);else{B.set(p,z);break;}}
   }
   return B.size;
 }
 const f=faces.map(F=>F.length),b=f.map((x,k)=>x-boundaryRank(k)-boundaryRank(k+1));
 const dp=Array.from({length:1<<n},()=>Array(n).fill(0));
 for(let j=0;j<n;j++)dp[1<<j][j]=1;
 for(let s=1;s<1<<n;s++)for(let j=0;j<n;j++)if(dp[s][j])for(let k=0;k<n;k++)
   if(!(s>>k&1)&&A[j][k])dp[s|(1<<k)][k]+=dp[s][j];
 const H=dp[(1<<n)-1].reduce((a,b)=>a+b,0);
 const score=A.map(a=>a.filter(Boolean).length).sort((a,b)=>a-b);
 return {score,f,H,b,tri:faces[2].map(s=>Array.from({length:n},(_,i)=>i).filter(i=>s>>i&1).join(""))};
}
const eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
for(let n=3;n<=5;n++){
 const groups=new Map();
 for(let m=0;m<1<<(n*(n-1)/2);m++){
  const {score,f,H,b}=invariant(n,m),key=JSON.stringify([score,f,H]);
  if(groups.has(key)&&!eq(groups.get(key),b))throw Error("earlier collision");
  groups.set(key,b);
 }
 console.log({n,groups:groups.size});
}
for(const [n,u,v] of [[5,40,41],[6,88,156]]){
 const a=invariant(n,u),b=invariant(n,v);
 if(!eq(a.score,b.score)||!eq(a.f,b.f)||eq(a.b,b.b)||(n===6&&a.H!==b.H))throw Error("witness");
 console.log(n,a,b);
}
```
