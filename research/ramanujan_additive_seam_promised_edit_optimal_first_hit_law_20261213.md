# Optimal randomized first-hit law for a promised seam edit

Fix a known minimum mask on q=2^n named rows and let K be its common fiber direction, k=dim(K), b=n−k. A direct query reads one named edge. **There is exactly one edited row**. The type is promised: cheap means d|K≠0; transverse means 0≠d∈K⊥. Put m=k for cheap edits, m=b for transverse edits. The exact randomized worst-case-expected number of queries to find the **first changed edge** is
```
  3q/4 − mq/[2(2^m−1)] + 1/2.
```
The same schedule is minimax at each tail threshold. For the ordinary three-bit seam, a cheap edit has exact mean 3q/4−(n−3)q/[2(q/8−1)]+1/2; a transverse edit has mean 15q/28+1/2, in agreement with the [independent transverse calculation](https://github.com/eliottcassidy2000/math/commit/be62c8934deee44d45e816ab6278b70c9637b104). These are not full-reconstruction optima or expectations with the unchanged mask included in the worst case.

## The balanced rank lower bound

Take the edited row and its legal covector uniformly. For each fixed random seed of an adaptive strategy, before the first changed edge there is just one zero-response path. At time t consider its fixed query graph of t edges, and write g_v for the degree at v and S_v for the span of its queried incident directions. Each reported zero says the covector annihilates that direction if v is the edited row.

For a transverse edit, the fraction of legal covectors at v surviving these tests is (2^(b−dim(pi S_v))−1)/(2^b−1), where pi is projection to V/K. It is at least (2^(m−min(g_v,m))−1)/(2^m−1). For a cheap edit, write r_v=dim S_v and s_v=dim(pi S_v). The **number** of surviving legal covectors is
```
  2^(n−r_v) − 2^(b−s_v).
```
If g_v≤k, this is at least 2^b(2^(k−g_v)−1), using r_v≤g_v and s_v≥0. If g_v>k, the lower bound zero is enough. After normalizing by 2^b(2^k−1), we obtain exactly the same degree lower bound with m=k.

The function g↦2^(m−min(g,m))−1 is decreasing and discretely convex: its successive differences increase up to zero. Since Σg_v=2t, the smallest possible summed survival lower bound is attained by degrees differing by at most one. This proves a simultaneous tail lower bound under the uniform concealed input, for every adaptive randomized strategy and every time t.

## Matchings attain every bound

For cheap edits take a basis of K; for transverse edits take lifts of a quotient basis. Each direction defines a perfect matching. Read one matching at a time. At time t=j q/2+s, with 0≤s<q/2, the 2s endpoints already queried in the current matching have rank j+1 and the others rank j. All local spans attain the bound above, so the survival probability is exactly
```
  [(q−2s)(2^(m−j)−1)+2s(2^(m−j−1)−1)]/[q(2^m−1)].
```
It is zero at t≥mq/2. Randomly conjugate the schedule by an affine automorphism preserving K to make this law hold for **each individual edit**: that group is transitive on admissible pairs (row, covector) of either type. In coordinates K⊕W, independent changes of bases in K,W and a linear shear W→K give the covector transitivity; translations then set the row arbitrarily. The uniform-input lower bound consequently matches the randomized worst-case tail, not just the average seed.

Equivalently the hitting time is (J−1)q/2+U, where J has weights 2^(m−j)/(2^m−1) for j=1,…,m and U is independently uniform on 1,…,q/2. Sum the tails to obtain the displayed mean. With the earlier [two-endpoint recovery step](https://github.com/eliottcassidy2000/math/blob/0c45aad2da7a6ab2bead1135c7e828269c917573/research/ramanujan_additive_seam_exact_adaptive_direct_edge_reconstruction_20261213.md), this gives exact leading mean reconstruction rates with O(n) extra queries at most; a decoder that infers an edit before witnessing it can exhibit a changed edge using one further query, so it cannot save more than one below the first-hit bound.

The archived [tiling coset law](https://github.com/eliottcassidy2000/math/blob/08b987ef9b06730826a7913ff78a52a1207381cc/01-canon/theorems/THM-452-doubling-tiling-coset-law.md) separates the internal kernel and transverse comparison blocks. Here that split selects two different families of optimal matching schedules; it is not a reflection-defect result.

## Replay

The code below enumerates every legal edit in several small named spaces, checking the exact survival count at every query and the first moment.

```js

const parity=x=>{let z=0;for(;x;x&=x-1)z^=1;return z;};
function audit(n,k,cheap){
 const q=1<<n,b=n-k,m=cheap?k:b,K=(1<<k)-1,bank=[];
 for(let j=0;j<m;j++){
  const e=1<<(j+(cheap?0:k));
  for(let x=0;x<q;x++)if(x<(x^e))bank.push([x,x^e,e]);
 }
 const hist=new Array(bank.length+1).fill(0);let N=0;
 for(let v=0;v<q;v++)for(let f=1;f<q;f++)if(!!(f&K)===cheap){
  const i=bank.findIndex(([x,y,e])=>(x===v||y===v)&&parity(f&e));
  if(i<0)throw Error('miss');hist[i+1]++;N++;
 }
 let live=N;
 for(let t=0;t<bank.length;t++){
  live-=hist[t];
  const j=Math.floor(2*t/q),s=t-j*q/2,a=2**(m-j)-1,b=2**(m-j-1)-1;
  if(live*q*(2**m-1)!==N*((q-2*s)*a+2*s*b))throw Error([n,k,t,live]);
 }
 const weight=hist.reduce((a,b,i)=>a+b*i,0),P=2**m-1;
 if(4*P*weight!==N*(3*q*P-2*m*q+2*P))throw Error('mean');
 return [q,k,cheap,N,weight/N];
}
console.log([[4,1],[5,2],[6,3],[7,4]].flatMap(([n,k])=>[audit(n,k,true),audit(n,k,false)]));

```
