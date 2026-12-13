# One bridge changes the actual Catalan rounding bill on cubic shores

The [perfect-matching ledger](https://github.com/eliottcassidy2000/math/commit/9c86cc26265f866a501333da2f7a7adc0f9a2bb6) gives the exact loss 3ℓ(W) on Petersen and on cubic bipartite shores. Here is a different exact profile on an infinite family of connected triangle-free cubic shores: **ℓ(W)+ℓ(2W)**. The difference is in actual edge loss, not merely which charts fail.

Use that ledger's marked Erdős #600 model: all private center widths are the same even 2k, k≥2, cap K≥2, Catalan-divisible shore widths are deep in the central chamber, and the large normalized total is W modulo the odd modulus p=2k+1. With phase r_v at a shore vertex, an edge uv costs ℓ(r_u+r_v), the actual loss from its relaxed edge score. The local table ℓ is nonnegative and subadditive by gluing physical charts, and its only zero is at residue zero. Widths with any prescribed phases summing to W lift near the common large scale.

## A general factor lower bound

For any spanning t-regular edge set F, the sum of its edge labels is tW modulo p. Subadditivity gives cost at least ℓ(tW) on F. If the host edges decompose into regular spanning factors of degrees t₁,…,tⱼ, the lower bound is their sum of ℓ(tᵢW). In particular any cubic host with a perfect matching costs at least ℓ(W)+ℓ(2W): its complement is a 2-factor. This also proves that on such a host nonzero mass requires at least two non-tight charts, since each factor has nonzero aggregate residue.

## Attaining the matching-plus-cycle lower bound

Take two connected cubic bipartite graphs, for example two copies of K₃,₃ or any larger connected cubic bipartite graphs. Subdivide one chosen edge u–v in each copy once, giving ports x and y, then join x to y by a bridge. This preserves simplicity and triangle-freeness and gives a connected cubic graph. Every perfect matching must use the bridge because each side has odd order. A matching exists: in each old cubic bipartite graph choose a perfect matching that avoids the subdivided edge (the edges split into three perfect matchings); add the bridge to those two matchings.

On one lobe put phase W on its old left part and −W on its old right part, with u on the left; also set x=W. The old parts were equal in size, so its mass is W. On the other lobe every phase is zero. In the charged lobe all old edges are tight, xv is tight, and xu costs ℓ(2W). The bridge costs ℓ(W) and no other chart loses anything. This attains the factor bound exactly. Attaching one private center per edge realizes the shore graph in the one-page chart model. For W≠0, exactly two charts fail at optimum in count, as is also directly visible from the two-factor proof.

For every k,K there is a residue with genuine saving from the Petersen formula: take nonzero W maximizing ℓ. Then ℓ(W)>0 and ℓ(2W)≤ℓ(W), so the bridged shore loses at most 2ℓ(W), strictly below 3ℓ(W). There is no need to know the numerical local loss table. To compare hosts at the same number of vertices and degree, the smallest bridged example has 14 shore vertices; the bipartite 14-vertex circular ladder is not needed (its 7-cycles are odd). Instead use the 14-vertex Heawood graph, or the explicit bipartite cubic with vertices aᵢ,bᵢ indexed by Z/7 and each aᵢ adjacent to bᵢ,bᵢ₊₁,bᵢ₊₂. Both compared hosts have the same relaxed score at the same prescribed total, but different optimal actual chart sums for at least one residue. This does not classify unrestricted #600 extremizers or settle either limit.

## Replay

For seven subadditive tables, enumerate both port and mass in one subdivided K₃,₃, then join two tables using the exact cost at the bridge. This enumerates all 6,590,679 lobe assignments across the tables and checks 39 residue minima. Numerical tests check the modular optimization, not the actual local chart table; the latter is covered by the subadditivity proof.

```js
function makeCore(t){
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
let checked=0, assignments=0;
for(const w of [[0,2,3],[0,4,1],[0,2,9,3,5],[0,3,9,9,1],[0,9,2,11,3,8,1],[0,8,2,9,6,2,5],[0,2,3,5,7,1,12,6,9]]){
 const L=closure(w),p=L.length,a=core(L),out=Array(p).fill(Infinity);assignments+=p**7;
 for(let i=0;i<p;i++)for(let j=0;j<p;j++)for(let x=0;x<p;x++)for(let y=0;y<p;y++){
  const m=(i+j)%p;
  out[m]=Math.min(out[m],a[i*p+x]+a[j*p+y]+L[(x+y)%p]);
 }
 for(let m=0;m<p;m++){
  if(out[m]!==L[m]+L[2*m%p])throw Error([L,m,out]);checked++;
 }
}
console.log({checked,assignments});

```
