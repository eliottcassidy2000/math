# Exact lobe elimination for physical Catalan rounding without a perfect matching

In the [shared central Catalan model](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6), use the actual nonnegative subadditive loss function ℓ on Z/p, with ℓ(0)=0. An edge uv costs ℓ(r_u+r_v). Sufficiently large common shore scales realize every phase vector with prescribed mass W. [The bridge example](https://github.com/eliottcassidy2000/math/commit/374867ff88f99f5b4a390ed27b69864a907f91dd) still has a perfect matching. We now eliminate whole lobes at their marked ports, including on regular hosts with none.

## Exact elimination of a deleted-vertex lobe

Let d=2k+1≥3 here denote the **shore degree**, independently of chart parameters. Start with a d-regular bipartite graph of girth at least six. Delete a vertex on its left side, pair all but one of its old neighbors by new edges, and retain the unpaired neighbor as the port. The port has degree d−1; the new graph is triangle-free because any triangle using a new pair edge would give a 4-cycle through the deleted vertex. This is the lobe in [Hadamard's paired construction](https://github.com/eliottcassidy2000/math/commit/518aaf1e5d20ef322c58075140a4135d4e676b80).

With lobe mass m and port phase x, its internal cost is at least
```
k ℓ(2m) + ℓ(m-x).
```
Decompose the original bipartite graph into d perfect matchings; the deleted vertex has a different neighbor on each matching. After deletion the matching indexed by neighbor a sees all lobe mass except r_a, so pays at least ℓ(m−r_a). Group each new pair ab with its two indexed matching remnants. Their three aggregate labels sum to 2m, giving ℓ(2m) per pair. What remains sees m−x. This is an edge partition, not a relaxation that double counts a charge.

Replace the phase configuration inside this lobe by m on every surviving right vertex and −m on every surviving left vertex. The right side has one extra vertex, so mass remains m. Now the port equals m, all old edges are tight, and the new pairs pay exactly kℓ(2m). Changing each incident connector label from x+z to m+z costs at most ℓ(m−x) extra by subadditivity. Each lobe has just one connector. If two ports are connected directly, apply the argument to the two ends successively. Thus **normalizing every lobe to its own mass cannot make the optimum worse**.

Contract each lobe to a leaf of a connector skeleton. Give its leaf phase m and an on-site penalty kℓ(2m). Other skeleton vertices have their ordinary phases; connector edges keep the original sum cost ℓ. Preserve the sum of skeleton phases. The minimized objective on this reduced graph is **exact**, and each reduced assignment has a physical chart lift. This removes the entire interior of a lobe, not just the binary information about which edges fail.

## Odd hub without a perfect matching

Join the ports of d such lobes to a new hub of degree d. Each lobe has odd order and is attached by a single bridge. Every perfect matching would have to include all d bridges incident to the hub, so no perfect matching exists. The graph can be connected and triangle-free and is d-regular. Its exact loss is
```
min [ Σ_i (kℓ(2m_i) + ℓ(m_i+z)) : z + Σ_i m_i = W ],
```
where z is the hub phase. For each z, take a d-fold cyclic min-plus convolution of the function m ↦ kℓ(2m)+ℓ(m+z) and evaluate at W−z. This takes O(d p³) arithmetic using naive pairwise convolution, regardless of the lobe sizes.

The [double-cover bound](https://github.com/eliottcassidy2000/math/commit/a7920a0575fd9291912a399c430d35f1f99455d2) gives a lower bound dℓ(2W)/2, and putting the mass on one lobe gives upper bound kℓ(2W)+ℓ(W). Subadditivity alone cannot make the latter exact for every residue. For the synthetic subadditive table at p=13,
```
ℓ = (0,16,6,8,12,14,16,8,22,14,4,20,10),
```
the cubic hub at W=11 pays exactly 32, not the one-lobe cost 34; (z;m₁,m₂,m₃)=(2;0,1,8) attains 32. This table only tests the scope of the subadditivity argument; no claim that it is the Catalan edge-loss table for an actual cap.

## The subdivided-edge cubic lobe, conditioned exactly

For a cubic bipartite core with a marked edge subdivided at x, the old graph's perfect matchings can be partitioned so one contains the subdivided edge. The two untouched matchings each see the old-vertex mass m−x; the third, with the marked edge replaced by two edges, sees m+x. Hence the exact *internal* loss is at least 2ℓ(m−x)+ℓ(m+x). To attain it, put alternating ±x on the old bipartition, then add m−x at the old marked endpoint whose phase was +x. Its two other incident edges each get m−x, one port edge gets m+x, and every other edge is tight. This gives the full two-variable table, not just the optimum after erasing x. Normalizing the port also cannot increase the total: the change in internal charge costs at most ℓ(m−x), as does the change in its connector; the two removed charges pay for both. Thus cubic hubs can use either kind of lobe.

[Original Erdős #600](https://www.erdosproblems.com/600) remains open; these are exact costs for a prescribed family, not unrestricted extremizers.

## Replay

The exact conditioned formula matches 247 port/mass states across seven synthetic subadditive tables on subdivided K₃,₃; enumerating hub phases verifies the strict synthetic example. The proof covers all valid actual Catalan tables symbolically.

```js
function makeCore(){
 const E=[];
 for(let a=0;a<3;a++)for(let b=3;b<6;b++)if(a!==0||b!==3)E.push([a,b]);
 return E.concat([[0,6],[3,6]]);
}
function closure(w){
 const p=w.length, L=w.slice();
 for(let t=0;t<p;t++)for(let i=0;i<p;i++)for(let j=0;j<p;j++)
  L[(i+j)%p]=Math.min(L[(i+j)%p],L[i]+L[j]);
 return L;
}
function core(L){
 const p=L.length,E=makeCore(),best=Array(p*p).fill(Infinity), r=Array(7).fill(0);
 function scan(i,m){
  if(i===7){
   let c=0;for(const [u,v] of E)c+=L[(r[u]+r[v])%p];
   const k=m*p+r[6];if(c<best[k])best[k]=c;return;
  }
  for(let a=0;a<p;a++){r[i]=a;scan(i+1,(m+a)%p);}
 }
 scan(0,0);return best;
}

function hub(L){const p=L.length,out=Array(p).fill(Infinity),weights=[];for(let z=0;z<p;z++)for(let a=0;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){const m=(a+b+c+z)%p;let v=0;for(const u of [a,b,c])v+=L[2*u%p]+L[(u+z)%p];if(v<out[m]){out[m]=v;weights[m]=[z,a,b,c];}}return {out,weights};}
let states=0;
for(const w of [[0,2,3],[0,4,1],[0,2,9,3,5],[0,3,9,9,1],[0,9,2,11,3,8,1],[0,8,2,9,6,2,5],[0,2,3,5,7,1,12,6,9]]){
 const L=closure(w),p=L.length,a=core(L);
 for(let m=0;m<p;m++)for(let x=0;x<p;x++){
   if(a[m*p+x]!==2*L[(m-x+p)%p]+L[(m+x)%p])throw Error([L,m,x]);
   states++;
 }
}
const L=[0,16,6,8,12,14,16,8,22,14,4,20,10];
if(String(closure(L))!==String(L)||hub(L).out[11]!==32)throw Error('mixed synthetic table');
console.log({states,example:hub(L).weights[11]});

```
