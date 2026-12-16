# Odd conflict cycles save fixed XORs; complete multipartite conflicts use a spread

The [726,960-block wheel family](https://github.com/eliottcassidy2000/math/blob/ef0f823ba7981980b7b7dbb15c3bdee6a4182352/research/gilbreath-wheel-alias-fixed-adaptive-and-error-parity-costs.md) has a bipartite conflict graph, so its legal differences fill the whole swap cube. The following graph-level extension classifies two nonbipartite families. It concerns hypothetical conflict graphs with the same independent-set observation rule, not a claim that these graphs occur on a prime tape. As in the [observation-layer atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/exact-vs-noisy-traces/README.md), one pool returns one XOR of named swap indicators; the error is on that returned bit.

## Difference supports and the odd-cycle bound

For any graph G on n swap labels, the difference of two independent sets has bipartite induced support. Conversely every set with bipartite induced support is the XOR of its two color classes. Thus a linear bank needs its kernel to avoid nonzero vectors of bipartite support. For an error-and-erasure budget (e,s), each nonzero bipartite support must map to weight at least 2e+s+1.

Let τ be the size of an odd-cycle vertex transversal and ν the largest number of vertex-disjoint odd cycles. Restrict the input to vectors on the complement of a smallest transversal: it is a full dimension-(n−τ) linear space of legitimate differences, so every error-correcting bank must be at least as long as a binary linear code of dimension n−τ and distance 2e+s+1. Conversely take a kernel spanned by the full supports of ν disjoint odd cycles. Any nonzero sum contains one of them, hence is not bipartite. Encode the quotient using a shortest code of dimension n−ν and the same distance. When τ=ν the bounds coincide, including for disjoint odd cycles and a bipartite remainder. With one lie, a dimension-k output code needs exactly k+r bits where 2^r≥k+r+1 and r is minimal.

For a single odd cycle whose vertices are replaced by independent buckets of sizes b_i, joining consecutive buckets completely, an induced support is nonbipartite precisely if it meets every bucket. If one bucket is empty it reduces to blowups of paths; if all are nonempty choose one representative per bucket. The kernel must project injectively to each bucket; the maximum dimension is min b_i, attained by diagonally embedding that many bits into all buckets. Conversely the entire space of vectors zero on a smallest bucket is a legal difference space of dimension n−min b_i. This gives the same exact coding law with k=n−min b_i, for any distance. In physical terms the invisible bits must be shared across every position around the odd cycle, not merely hidden in one local pair.

## Complete multipartite graphs: the projective line is the sharp capacity

Use r≥2 buckets of the same size b, and join every vertex between distinct buckets. A legal swap set is supported on a single bucket; differences may use any two buckets. Restricting to two buckets forces a binary linear code of dimension 2b at the output. For r≤2^b+1 that lower bound is sharp for every distance: identify each bucket with F=F_(2^b) and map it linearly to a different one-dimensional F-subspace of F². Distinct lines meet at zero, so every nonzero difference on two buckets survives. Then encode the resulting 2b bits in the shortest binary linear code of the required distance.

For noiseless fixed reads, 2b output bits work **iff** r≤2^b+1: the images of the buckets must have dimension b and be disjoint outside zero. Counting their nonzero vectors gives r(2^b−1)≤2^(2b)−1. The slope lines attain equality. In particular with b=2, up to five buckets need only four noiseless reads or seven reads against one lie; a sixth bucket breaks the four-read design. This is why clique conflict and odd-cycle conflict can save quite different amounts: the first can encode by a spread, the second by a shared diagonal.

## Small exact feedback checks on plain odd cycles

The fixed noiseless cost for the odd cycle C_n is n−1. Exhaustive parity decision-tree search on the independent sets attains the information lower bound for the following n:
```
n            3   5   7   9   11   13
states       4   11  29  76  199  521
feedback     2   4   5   7   8    10
root mask    3   3   11  43  43   171
```
The search uses all nonzero XOR masks, drops a split if either branch exceeds the remaining binary leaf budget, tries nearest-balanced splits then smaller masks first, and recurses on each branch. This finite check does not assert information-optimal feedback for every odd cycle.

<details><summary>Exact parity-tree replay</summary>

```js
function tree(n){
 const B=1<<n, P=Uint8Array.from({length:B},(_,q)=>{
   let p=0;for(;q;q&=q-1)p^=1;return p;
 });
 const U=Array.from({length:B},(_,x)=>x)
   .filter(x=>!(x&(x<<1))&&!(x&1 && x>>(n-1)&1));
 const failed=new Set();
 function go(S,d){
   if(S.length===1)return S[0];
   if(!d||S.length>1<<d)return null;
   const key=S.join()+"/"+d;
   if(failed.has(key))return null;
   let opts=[];
   for(let q=1;q<B;q++){
     let k=0;for(const x of S)k+=P[q&x];
     if(k&&k<S.length&&Math.max(k,S.length-k)<=1<<(d-1))
       opts.push([Math.abs(2*k-S.length),q]);
   }
   opts.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
   const seen=new Set();
   for(const [,q] of opts){
     let C=[[],[]];for(const x of S)C[P[q&x]].push(x);
     const partition=C[P[q&S[0]]].join();
     if(seen.has(partition))continue;
     seen.add(partition);
     const x=go(C[0],d-1);if(x===null)continue;
     const y=go(C[1],d-1);if(y!==null)return [q,x,y];
   }
   failed.add(key);return null;
 }
 const d=Math.ceil(Math.log2(U.length)), T=go(U,d);
 if(!T) throw Error("no tree");
 for(const x of U){
   let t=T,k=0;
   while(Array.isArray(t)){t=t[1+P[x&t[0]]];k++;}
   if(t!==x||k>d)throw Error("bad tree");
 }
 return [U.length,d,T[0]];
}
const rows=[3,5,7,9,11,13].map(tree);
if(JSON.stringify(rows)!=="[[4,2,3],[11,4,3],[29,5,11],[76,7,43],[199,8,43],[521,10,171]]")
 throw Error("unexpected replay");
```
</details>
