# Odd double seams: one long registered cycle saves the path layer

**Status: PROVED.** Let n=2r+1≥3. In the named cross block K_(n,n) omit the identity matching and the registered matching (u,σ(u)), where σ is any permutation of the common name set. If σ has a cycle of length at least r+1, the surviving comparisons need exactly **r named path layers**. This can hold even when σ has many odd cycles. For example an (r+1)-cycle with r fixed names saves the layer.

This complements [the perpendicular-seam construction](https://github.com/eliottcassidy2000/math/commit/5be0268f5e01c1b925ba282e3966853b296e5876), which uses a transversal of cut edges with disjoint underlying names. The new transversal is a directed *path* in the common name set; it deliberately reuses names across shores. It is not a claim about unmarked Hamilton totals.

## The signed staircase of cut addresses

Use the same labels Z/n on both shores. Keep the identity matching out from the start. For j=0,…,r−1 pair the cyclic shift matchings of shifts 2j+1 and 2j+2. Their union is a Hamilton cycle: traversing two edges changes the left label by ±1. Let the first r+1 consecutive names of the chosen σ-cycle be labeled
```
0, 1, −1, 2, −2, 3, −3, …       (stop after r+1 names).
```
The successive signed differences are 1,−2,3,−4,…,(-1)^(r+1)r. Reduced modulo n, they are exactly the r odd representatives 1,3,…,2r−1: the positive odd differences lie at most r and the images of negative even differences lie above r. Their distinctness and the count prove the claim. Hence exactly one of these registered σ-edges cuts each paired-shift cycle. The remaining σ-edges can be deleted without creating a cycle or increasing degree. This gives r edge-disjoint spanning subgraphs that are forests of paths, covering the remaining block. Every row has degree at least n−2=2r−1, so fewer than r layers cannot cover it.

## Necessary budget and the single-cycle boundary

If σ moves m names, the union of the deleted matchings has n+m edges. Each path layer contains at most 2n−1 edges. The difference between the retained edge count and the capacity of r layers is exactly r−m. Therefore m<r is impossible in r layers, and if m=r every layer would have to be a spanning Hamilton path. The full square has an r+1-layer construction, so the impossibility gives exactly r+1 when m<r.

For a registration with a single nontrivial cycle of length m, this proves the exact answer off the boundary m=r: r when m≥r+1, r+1 when m≤r−1. It does not decide the boundary at all sizes or classify arbitrary permutations. At n=5 the boundary transposition does attain two layers: after a common relabeling let the transposition be (0 1), use shifts (1,2) and (3,4), and cut at (0,1) and (1,0) respectively. In contrast, for n=7 the consecutive-shift technique cannot handle one 3-cycle with exactly three moved names: the three cut shifts would have to sum to 0 modulo 7, whereas one shift from each of {1,2},{3,4},{5,6} has sum between 9 and 12. This only obstructs this particular construction.

## Finite check

The following exact checker covers 560 combinations of width and long-cycle length through n=65, irrespective of the analytical argument.
```js
const mod=(a,n)=>(a%n+n)%n;
function check(n,ell){
 const r=n>>1;
 const name=[0];for(let i=1;i<=r;i++)name.push(mod(name.at(-1)+(i&1?i:-i),n));
 for(let x=0;x<n;x++)if(!name.includes(x))name.push(x);
 const pi=Array.from({length:n},(_,x)=>x);
 for(let i=0;i<ell;i++)pi[name[i]]=name[(i+1)%ell];
 const cut=Array.from({length:r},()=>null);
 for(let i=1;i<=r;i++){
  const d=mod(name[i]-name[i-1],n),j=(d-1)>>1;
  if(cut[j]||!(d&1))throw Error("bad shift");cut[j]=[name[i-1],name[i]];
 }
 let seen=0;
 for(let j=0;j<r;j++){
  const ds=[2*j+1,2*j+2],parents=Array.from({length:2*n},(_,i)=>i);
  const find=x=>x===parents[x]?x:(parents[x]=find(parents[x]));
  for(let u=0;u<n;u++)for(const d of ds){
   const v=mod(u+d,n);if(u===cut[j][0]&&v===cut[j][1]&&pi[u]!==v)throw Error("cut not deleted");
   if(v===pi[u])continue;
   const a=find(u),b=find(n+v);if(a===b)throw Error("cycle");parents[a]=b;seen++;
  }
 }
 if(seen!==n*n-(n+ell))throw Error("wrong coverage");
}
let checks=0;
for(let n=3;n<=65;n+=2)for(let e=(n+1)/2;e<=n;e++){check(n,e);checks++;}
if(checks!==560)throw Error(checks);
```
