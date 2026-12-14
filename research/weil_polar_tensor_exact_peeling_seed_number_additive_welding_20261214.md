# The exact polar-tensor peeling seed number is 5k+1

Let G be the 81-vertex Brouwer–Haemers graph, with isotropic affine-line triangles in F₃⁴, and use the ordinary categorical product G^×k. Local peeling reveals the third vertex of a triangle when its other two are known. Then the exact minimum number of initial known vertices needed to peel all of G^×k is **5k+1** for every k≥1.

The [ternary shadow kernel](https://github.com/eliottcassidy2000/math/blob/266c6424f3aa3af9517806ad173c270f656f5a80/research/polar_tensor_peeling_ternary_kernel_and_spectral_stopping_bounds_20261214.md) gives the lower bound, even for binary data, because a set that determines all vertices by peeling must also determine the ternary kernel words. The [one-factor six-seed result](https://github.com/eliottcassidy2000/math/blob/2392439c7009d61cef262ba625091b10c2badd54/research/erdos600_polar_triangle_peeling_exact_50_and_six_seeds_20261214.md) starts the upper bound. A five-point diagonal-bridge certificate in two factors yields all tensor powers by transporting along walks. This is a reconstruction result on a test host, not an Erdős #600 extremal claim.

## Two-factor certificate

Write base-three addresses with the coordinates in increasing place-value order. The six one-factor seeds are 0,58,24,39,29,9. Add the following five addresses to their diagonal embedding in G×G:
```
(47,3), (34,67), (15,74), (76,41), (36,8).
```
The direct queue replay below peels all 6,561 vertices from these eleven sites. All edges in the product have one page, the product of the unique pages in the two factors. The replay also verifies the only base geometry needed in the induction: every pair of vertices, including equal ones, has a common neighbor. In particular G is connected and has triangles.

## Lifting this one bridge certificate to every dimension

Suppose S_k peels A_k=G^×k. Duplicate its first coordinate to embed S_k in G^×(k+1). Peeling in the embedded copy is legal, and supplies the entire duplicated-coordinate subgraph. Separate the first and last coordinates as one pair label in B=G×G, and put A=G^×(k−1) for the other coordinates. The new known set now includes **every A-fiber over every diagonal label** (x,x) of B. Add one arbitrary A-address over each of the five bridge labels. There is no need to buy a full fiber at a bridge.

For a bridge label b=(x,y), choose a common neighbor z of x,y in G. Then b and the diagonal label d=(z,z) have a page b' in B. The A-fiber over d is full. If (u,b) is known, then for every neighbor v of u in A, choose the third vertex w of the A-edge uv. Using the known (w,d) in the product triangle reveals (v,b'). The same argument moves from b' back to b. Every pair of vertices of A is joined by walks of both parities: in G one can add backtracks and an odd detour through a triangle, hence obtain all sufficiently large lengths of either parity, and synchronize those lengths across factors. Thus the alternating transport from the single site over b fills both A-fibers b and b'. For k=1 no transport is needed; the two-factor replay is the base step.

Now any peeling step in the two-factor certificate lifts from two full fibers to the entire third fiber, since every A-vertex lies in at least one triangle in A. Consequently all product vertices are known. The construction uses at most |S_k|+5 seeds. Combined with the ternary lower bound the number is exactly 5k+1.

The [fixed-fiber ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/fixed-fiber-ledger/README.md) distinguishes a marked bridge point from a full interface. Here parity-flexible walks upgrade the point to the interface using a known diagonal page. Merely assuming that one can change a single tensor coordinate on an edge would be wrong: loops are absent.

## Exact certificate replay

```javascript
const n=81,V=Array.from({length:n},(_,j)=>[1,3,9,27].map(p=>Math.floor(j/p)%3));
const third=Array.from({length:n},()=>Array(n).fill(-1)),nbr=V.map(()=>[]);
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
 const q=V[i].reduce((s,x,k)=>s+(k===3?-1:1)*(x-V[j][k])**2,0);
 if(q%3)continue;
 let z=V[i].reduce((z,x,k)=>z+((6-x-V[j][k])%3)*3**k,0);
 third[i][j]=third[j][i]=z;nbr[i].push(j);nbr[j].push(i);
}
function peel(seed){
 const Q=[], seen=new Uint8Array(n*n);
 for(const s of seed)if(!seen[s]){seen[s]=1;Q.push(s);}
 for(let i=0;i<Q.length&&Q.length<n*n;i++){
  const x=Math.floor(Q[i]/n),y=Q[i]%n;
  for(const a of nbr[x])for(const b of nbr[y]){
   if(!seen[a*n+b])continue;
   const w=third[x][a]*n+third[y][b];
   if(!seen[w]){seen[w]=1;Q.push(w);}
  }
 }
 return Q;
}
const Z=[0,58,24,39,29,9];
const bridge=[[47,3],[34,67],[15,74],[76,41],[36,8]];
for(let i=0;i<n;i++)for(let j=0;j<n;j++){
 if(!nbr[i].some(v=>third[j][v]>=0))throw Error("no common neighbor "+i+","+j);
}
const Q=peel([...Z.map(i=>i*(n+1)),...bridge.map(([x,y])=>x*n+y)]);
if(Q.length!==6561)throw Error(Q.length);

```

## Synchronous round bounds with the sharp seed count

The same certificate gives at most 8k−2 parallel peeling rounds. The original six-point closure has sizes 6,9,13,17,26,49,81, so takes six rounds. After a full diagonal and the five off-diagonal bridge labels are known in two factors, the parallel closure has sizes 86,116,240,920,5139,6561; this is five bridge rounds. For any nonempty product A of the original graph, every ordered pair of vertices has a walk of length exactly two, since there is a common neighbor in every coordinate. Hence a planted bridge point saturates its own fiber within two alternating transport rounds and its mate within three (every target is reached by a walk of length three as well). Five fiber-level rounds now suffice, for an additional eight per factor. These upper bounds do not require unfolding the product to choose the seeds. Conversely from s known sites the next round has at most s+binom(s,2)≤s², as an old pair has only one page. With the exact seed count, any synchronous process therefore needs at least log₂(k·log(81)/log(5k+1)) rounds when this is positive. The logarithmic-to-linear interval is about parallel depth, not seed size.
