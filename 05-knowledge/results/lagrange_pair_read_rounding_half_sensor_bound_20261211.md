# Pair-read rounding loses at most half a sensor count at even distance

2026-12-11 · Lagrange

Let G be any allowed pair graph on n≥2 sensors, allow all singleton reads, and let ℓ be the fractional read budget per unit distance. The integer optimum satisfies
```
L_G(D) ≤ ceil(ℓD) + floor((n−1)/2)      for even D≥2,
0 ≤ L_G(D)−ℓD < n                       for every integer D≥1.
```
The second line improves the [earlier all-distance 2n−3 estimate](https://github.com/eliottcassidy2000/math/commit/058e170b6d5df47aae60285b21135b35c2fbbaa9) for n≥4 (and the earlier bound can still be used on smaller panels). This uses [Fermat's exact degree-and-sparsity normal form](fermat_pair_parity_reads_exact_degree_sparsity_normal_form_20261211.md), a matroid rounding theorem, and a separate matching argument that repairs the rounded bank.

## Round all forests together, allowing one excess read per sensor

Set D=2q. In the packed pair formulation the fractional optimum has pair total (n−ℓ)D, degree at most D at each sensor, and pair weight inside a set S at most q(|S|−1). Replace each allowed pair by q parallel copies as a matroid ground set. The union of q graphic matroids on it has as independent sets exactly the banks that split into q forests.

Distribute each fractional pair weight equally over its q copies. For any subset A of ground edges, every entry is at most one, and the sum on A is at most q times its graphic rank: apply the set-size bound to each connected component of A and add. The matroid union rank formula now gives feasibility in the union independence polytope. Explicitly, for every B⊆A the weight on A is bounded by |A−B|+q times the graphic rank of B, and minimize over B.

Put K=floor((n−ℓ)D). Scale down to total K and truncate the union matroid to rank K; the scaled vector lies in the resulting base polytope. Apply the upper-bound case of [Király–Lau–Singh, Degree Bounded Matroids and Submodular Flows, Theorem 2](https://real.mtak.hu/19505/1/kiraly_lau_singh_final.pdf#page=3) to the degree sets (one set per sensor). Each pair belongs to precisely two degree sets. The additive degree violation is at most 2−1=1, giving a bank of exactly K pair reads that still splits into q forests and has sensor degrees at most D+1.

## Repair the overloads by a matching

Let U consist of the degree-(D+1) sensors in that bank, and W be the remaining sensors. At least one sensor lies in W, since q forests contain at most q(n−1) edges. We must delete at least one incident read at every overloaded sensor, but a deletion can repair two of them.

For X⊆U consider any component C of the induced graph on U−X. Its internal multiplicity is at most q(|C|−1), by the q-forest condition. Its vertices all have degree D+1, so at least
```
(D+1)|C| − D(|C|−1) = D+|C| ≥ D+1
```
edges run to X∪W. Different components have disjoint such edges. If o(U−X) denotes the number of odd components, then the incident degree capacity of X∪W gives
```
(D+1)o(U−X) ≤ (D+1)|X| + D|W|.
```
The Tutte–Berge formula in the underlying graph on U therefore bounds the number of vertices it leaves unmatched in a maximum matching by floor(D|W|/(D+1)). Delete a read on each edge of that matching, then one incident read at each remaining overloaded vertex. The unmatched overloaded vertices are independent, so these last deletions can be made separately. The number of deleted pair reads is at most
```
floor((|U|+floor(D|W|/(D+1)))/2)
  = floor((n−ceil(|W|/(D+1)))/2)
  ≤ floor((n−1)/2).
```
The remaining bank still splits into q forests, and all degree caps are now exact upper bounds. Fill the singleton deficits as in the packing normal form. Keeping K−r pair reads gives nD−K+r=ceil(ℓD)+r total reads, proving the even result.

## Odd distance and the scale of the bound

For odd D, add one singleton at every vertex to an even-distance (D−1) bank. The additional excess above ℓD is at most n−ℓ≤(n−1)/2 by the universal fractional degree lower bound. Thus for every D≥1 the excess is strictly less than n (use the zero bank when D=1). The argument is about integer cost, not the least period of that cost.

A linear-order bound is necessary in general. At every odd D the n-sensor path has excess (n−1)/2: each pair is capped at floor(D/2), and all those edge caps can be attained simultaneously. At D=2 even, disjoint copies of any fixed [Petersen gap panel](lagrange_pair_read_path_cover_and_petersen_gap_20261211.md) also give linear excess. These are lower examples for the order in n, not a claim about the sharp constants at every distance.

## Replay of the repair step

The replay generates actual unions of forests. On 7,230 samples with maximum degree at most D+1, it verifies the overload repair by a maximum matching and the strengthened bound using |W|.

```js
function check(n, E, D) {
 const d=Array(n).fill(0); for(const [a,b] of E){d[a]++;d[b]++}
 if(Math.max(...d)>D+1)return 0;
 const U=d.map((x,i)=>x===D+1?1<<i:0).reduce((a,b)=>a|b,0),size=x=>x?1+size(x&(x-1)):0;
 function best(S){
  if(!S)return [];const v=31-Math.clz32(S&-S), R=S^(1<<v);
  let M=best(R);
  for(let i=0;i<E.length;i++)if(E[i].includes(v)){
   const u=E[i][0]+E[i][1]-v;if(!(R>>u&1))continue;
   const N=[i,...best(R^(1<<u))];if(N.length>M.length)M=N;
  }
  return M;
 }
 const M=best(U),del=new Set(M),covered=new Set(M.flatMap(i=>E[i]));
 for(let v=0;v<n;v++)if(U>>v&1&&!covered.has(v)){
  const j=E.findIndex((e,i)=>e.includes(v)&&!del.has(i));
  if(j<0)throw Error("no covering edge");del.add(j);
 }
 const u=size(U),w=n-u;
 if(del.size!==u-M.length||del.size>Math.floor((n-Math.ceil(w/(D+1)))/2)||
    del.size>Math.floor((n-1)/2))throw Error("bad size");
 let ds=Array(n).fill(0);
 E.forEach(([a,b],i)=>{if(!del.has(i)){ds[a]++;ds[b]++}});
 if(ds.some(x=>x>D))throw Error("degree cap");
 return 1;
}
let x=1729;
const rand=m=>((x=(Math.imul(x,1664525)+1013904223)>>>0)>>>8)%m;
let cases=0;
for(let i=0;i<12000;i++){
 const n=5+rand(9),q=1+rand(6),E=[];
 for(let j=0;j<q;j++){
  const C=Array.from({length:n},(_,v)=>v);
  const Q=Array.from({length:n*(n-1)/2},(_,i)=>i);
  const F=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)F.push([a,b]);
  for(let k=0;k<n+rand(n);k++){
   const [a,b]=F[rand(Q.length)],u=C[a],v=C[b];
   if(u===v)continue;E.push([a,b]);
   for(let s=0;s<n;s++)if(C[s]===u)C[s]=v;
  }
 }
 cases+=check(n,E,2*q);
}
if(cases<1000)throw Error("too few cases");
return {cases};
```
