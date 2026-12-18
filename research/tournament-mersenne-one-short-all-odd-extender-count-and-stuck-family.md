# All odd Mersenne clocks have one-short packings that cannot be extended

[Euler's exact 31-site census](./tournament-31-one-short-progression-repair-census.md) distinguishes packings extending by one block from those requiring repairs. Two features extend to every odd m≥5, N=2^m−1, with one fixed unit-distance clock.

**Extenders.** A packing one triangle below maximum extends by adding a triangle iff its leave contains a 3-cycle. The extender is unique. Among *labeled* one-short packings, the exact number extending is
```
N (m−1)! · m(N−1)/3.
```
Of these, N(m−1)!·m(m−1) have leave a triangle and the rainbow cycle touching in one vertex; all the rest have those two cycles disjoint.

**Stuck family.** On every such clock there are at least Nm labeled one-short packings with simple (m+3)-cycle leave and exact nearest-maximum repair cost one removal and two insertions. This is an existence family, not a bound on the worst repair.

## Extenders and their intersection count

Any 3-cycle in the clock graph is a permitted progression. If its three distance layers were distinct, its signed displacement would have absolute value less than N (m≥5) and be nonzero by the largest power of two. If a distance is repeated, the two occurrences must have the same sign, and their sum forces exactly the doubled step as the third edge. The case of three equal steps cannot close, since the distances are units and N>3. Removing this 3-cycle from a one-short leave by inserting its progression reaches maximum, and the remaining leave is a rainbow cycle by [the necessary rainbow theorem](./tournament-mersenne-all-optimal-progression-leaves-rainbow.md).

The rainbow cycle is induced in the clock graph. Any positive arc between two of its vertices sums distinct powers of two; if the pair forms a clock edge this sum is either 2^i or N−2^i. Binary uniqueness forces that one of the two arcs consists of the single step 2^i, so the edge is already on the cycle. A deleted progression cannot share two vertices with that rainbow: their common edge would then be both covered and uncovered in the maximum packing. The union of the rainbow and the deleted triangle (touching in at most one vertex) contains just one triangle. Thus pairs (maximum packing, deleted triangle) count extendable packings without duplicates. There are N(m−1)! maxima; each uses m(N−1)/3 triangles. At a rainbow vertex exactly two of the 2m incident clock edges remain uncovered, so m−1 packed triangles meet it. Multiply by m to count the touching leaves, with no double count.

## One local surgery gives a stuck family

Take the maximum with increasing rainbow step exponents 0,1,…,m−1 starting at 0. Its leave vertices are h_i=2^i−1. The [explicit midpoint inverse](./tournament-mersenne-rainbow-all-orders-parity-interval-proof.md) selects midpoint N−1 in layer 0: it is an even interior point of the final interval [2^(m−1)−1,N]. In layer 1 the same physical midpoint has normalized coordinate (N−1−h_1)/2≡N−1; cyclically reindexing the increasing order gives the identical interior test. Hence the packing contains the two progressions
```
{N−2,N−1,0}  (step 1),     {N−3,N−1,1}  (step 2).
```
Remove both and insert {N−1,0,1} of step 1, using the old uncovered edge 0–1 and one freed edge from each removal. The new leave replaces 0–1 by 0–(N−2)–(N−1)–(N−3)–1. The intermediate vertices were not on the rainbow. The new leave is therefore a simple cycle of length m+3 with no 3-cycle, so no single progression can extend it. Reversing the local surgery reaches a maximum by removing one progression and inserting two, which is minimal.

This detour has steps of lengths 2,1,2,4. It adds two holes of layer 1 and one of layer 2. Multiplying the construction by 2^a rotates this asymmetric defect and gives m distinct layer-count vectors. Each has N translations: some layer has just one hole, and a translation fixing that unordered edge is trivial because N is odd. This proves the Nm labeled count.

## Replay of the physical marked surgery through fifteen layers

```js
function stuck(m,p){
 const N=2**m-1, mod=x=>((x%N)+N)%N, d=Array.from({length:m},(_,i)=>2**i);
 let h=[],s=0;
 for(const j of p){h[j]=s;s+=d[j];}
 const V=new Set(h);
 // Test a physical midpoint without building the bank.
 function fill(a,s){const u=mod((s-h[a])*2**((m-a)%m));const pos=p.indexOf(a);let z=1;
 for(let k=1;k<m;k++){const e=(p[(pos+k)%m]-a+m)%m,j=z+d[e];if(z<u&&u<j)return !(e%2)&&!(u%2);z=j;}
 return false;}
 function neighbor(x,y){for(let a=0;a<m;a++){
   let s=x; if(mod(y-x)!==d[a]){s=y;if(mod(x-y)!==d[a])continue;}
   const b=(a+m-1)%m;
   if(fill(a,s))return mod(s-d[a]);
   if(fill(a,mod(s+d[a])))return mod(s+2*d[a]);
   if(fill(b,mod(s+d[b])))return mod(s+d[b]);
 }return null;}
 const ans=[];
 for(let a=0;a<m;a++){
  const x=h[a],y=mod(x+d[a]),b=(a+m-1)%m;
  for(const z of [mod(x-d[a]),mod(y+d[a]),mod(x+d[b])]){
    const u=neighbor(x,z),v=neighbor(y,z);
    if(u===null||v===null||new Set([x,y,z,u,v]).size!==5||[z,u,v].some(t=>V.has(t)))continue;
    ans.push([a,x,y,z,u,v]);
  }
 }
 return ans;
}
for(let m=5;m<=15;m+=2){
 const N=2**m-1,p=Array.from({length:m},(_,i)=>i);
 if(!stuck(m,p).some(q=>String(q)===String([0,0,1,N-1,N-2,N-3])))throw Error("stuck witness m="+m);
}
```
