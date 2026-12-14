# One reversed arc realizes every zero-sum mod-seven seam defect

The [sevenfold Rule 90 seam](https://github.com/eliottcassidy2000/math/blob/8d930f3dec93fa3ec178f14d6101ff3c4cdd088d/research/rule90_chanpak_sevenfold_frobenius_integral_seam_20261214.md) folds marked Hamilton-path starting counts into p fibers of size seven. Coarse counts and fine differences from different charts can fail to glue, even when their ordinary count is identical. Here is a sharp realization of the entire obstruction group on **one** tournament shape, without arbitrary weights on paths. Compare [the one-arc marked digit compiler](https://github.com/eliottcassidy2000/math/blob/aa6ccc967ed1a8d1f10b1a45b0be354949a3b4d0/research/one_seam_linear_vertex_integral_frobenius_compiler_20261214.md), whose marks encode a different 2-adic target.

**Theorem.** Let p≥1 be any integer and δ∈F₇^p with Σδ_i=0. There are two labelings of the same 7p-vertex one-reversed-arc tournament, with the spine endpoints fixed, such that coarse starting counts from one and fine starting differences from the other have seam discrepancy δ. Both have the same exact Hamilton-path count 1+2^(7p−2). If z(δ) is the largest number of blocks in a partition of the p indices into zero-sum blocks, then the least number of transpositions of labels needed, over all starting labelings, is exactly p−z(δ). The worst over δ is p−ceil(p/7).

Here the coarse and fine records are genuine marked counts from two boards; the mixed pair is not claimed to be a tournament when it fails the seam. The widths p and 7p are not path counts. This proves neither arbitrary ordinary Chan–Pak count realization nor absolute-shtuka descent.

## Physical starting counts and the Fano alphabet

Use a transitive spine v₀,…,v_(7p−1) with just the endpoint arc reversed. There is one path not using the reversed arc, the increasing path. Every other path is a subset of the interior vertices in increasing order, then v_(7p−1), then v₀, then the remaining interior vertices in increasing order. Therefore each endpoint starts one path and interior vertex v_i starts exactly 2^(7p−2−i) paths for 1≤i≤7p−2: among subsets containing it as minimum, each larger interior vertex is free.

The interior residues of these counts form a nearly uniform supply of {1,2,4} mod 7. Its six oriented differences are exactly the six nonzero elements of F₇, once each. This is the small cyclic [Singer difference set](https://doi.org/10.1090/S0002-9947-1938-1501951-4); the difference property also follows by direct subtraction. Thus a transposition of two suitably marked starting vertices transfers any prescribed nonzero residue between two fibers, leaving the ordinary total fixed. Each color has at least floor((7p−2)/3)≥p−1 available interior vertices.

## Optimal transposition graph

Place the vertex labels into p fibers of size seven using the same endpoint labels in both charts. The rows of the coarse record are the sums of starting counts in each fiber. Since the fine record from the original labeling has mod-7 seam equal to its original coarse record, using it with the modified coarse record produces exactly the difference of those two sums.

For an upper bound, choose a partition into z(δ) zero-sum blocks. Each nonsingleton block can be ordered as a chain i₁,…,i_b. For edge (i_j,i_(j+1)), prescribe the change of the left endpoint to be F_j=δ_(i₁)+⋯+δ_(i_j), and the right endpoint the opposite. The chain telescopes to δ. An internally zero prefix would refine the maximal partition, so these edge transfers are all nonzero. Realize each by the unique ordered difference in {1,2,4}. This uses distinct vertices: each fiber is incident to at most two edges, and the endpoint vertices can be reserved even if they share a fiber. Each color is requested at most once per edge and hence at most p−1 times. Fill the unused slots arbitrarily. The p−z(δ) prescribed swaps are disjoint in their vertex labels.

Conversely, draw one edge per transposition between its two affected fibers. Even if subsequent swaps reuse a label, the total in each connected component remains fixed mod 7. The components are therefore a zero-sum partition of δ, and the number of edges is at least p minus the number of components, hence at least p−z(δ). A transposition inside one fiber contributes no change and cannot improve this bound.

For the worst case, every minimal nonempty zero-sum block has size at most seven: partial sums of the first seven entries force a shorter zero-sum part if the block is longer. Thus a maximal partition has at least ceil(p/7) blocks. Conversely take p−1 entries equal to 1 and the remaining one equal to 1−p mod 7. Any block not containing that distinguished entry has length divisible by seven, whereas the distinguished block needs at least the least positive integer congruent to p mod 7. Hence its maximum partition has exactly ceil(p/7) blocks. The bound includes p=1, where the only discrepancy is zero.

The resulting mismatch is the full augmentation-zero seam space, not just a defect from an artificial assignment of individual path weights. Under the earlier Rule 90 bridge, the mod-7 stencil is invertible on this seam, so no number of time steps erases a nonzero discrepancy. What remains open is any mechanism that insists on a *compatible* positive chart and simultaneously selects unrestricted integer path heights.

## Replay

The following enumerates all 19,608 zero-sum residue vectors for p=1,…,6. It computes an optimal zero-sum partition by subset DP, allocates distinct physical starting counts, checks the exact integer height before the swaps, and tests the seam and worst-case swap count.

```js
const mod=x=>(x%7+7)%7;
function partition(d){
 const N=1<<d.length,S=Array(N).fill(0),A=Array(N).fill(-1),W=Array(N).fill(0);A[0]=0;
 for(let x=1;x<N;x++){const b=x&-x;S[x]=mod(S[x^b]+d[Math.log2(b)]);}
 for(let x=1;x<N;x++)if(!S[x]){
  const b=x&-x;for(let y=x;y;y=(y-1)&x)if((y&b)&&!S[y]&&A[x^y]+1>A[x]){
   A[x]=A[x^y]+1;W[x]=y;
  }
 }
 const B=[];for(let x=N-1;x;){const y=W[x];if(!y)throw Error("partition");B.push(d.flatMap((_,j)=>y>>j&1?[j]:[]));x^=y;}
 return B;
}
function verify(){
 let checks=0;
 for(let p=1;p<=6;p++){
  const n=7*p,H=1n+(1n<<BigInt(n-2));let worst=0;
  for(let q=0;q<7**(p-1);q++){
   const d=[];let x=q;for(let j=0;j<p-1;j++){d.push(x%7);x=Math.floor(x/7);}d.push(mod(-d.reduce((z,v)=>z+v,0)));
   const parts=partition(d),bags={1:[],2:[],4:[]},coins=[];for(let t=0;t<n-2;t++){const v=1n<<BigInt(t);bags[Number(v%7n)].push(v);}
   const F=Array.from({length:p},()=>[]);F[0].push(1n,1n);
   const ops=[];
   for(const b of parts){let h=0;for(let j=0;j+1<b.length;j++){
    h=mod(h+d[b[j]]);const C=[1,2,4],A=C.find(a=>C.some(v=>mod(v-a)===h)),B=C.find(v=>mod(v-A)===h);
    if(!h||!bags[A].length||!bags[B].length)throw Error("supply");
    const k=b[j],l=b[j+1],u=F[k].length,v=F[l].length;
    F[k].push(bags[A].pop());F[l].push(bags[B].pop());ops.push([k,u,l,v]);
   }}
   for(const k of Object.keys(bags))coins.push(...bags[k]);
   F.forEach(f=>{while(f.length<7)f.push(coins.pop());});
   if(coins.length||F.flat().reduce((s,v)=>s+v,0n)!==H)throw Error("height");
   const U=F.map(f=>f.reduce((s,v)=>s+v,0n));
   for(const [k,u,l,v] of ops)[F[k][u],F[l][v]]=[F[l][v],F[k][u]];
   if(F.some((f,i)=>mod(Number((f.reduce((s,v)=>s+v,0n)-U[i])%7n))!==d[i]))throw Error("discrepancy");
   if(ops.length!==p-parts.length)throw Error("cost");worst=Math.max(worst,ops.length);checks++;
  }
  if(worst!==p-Math.ceil(p/7))throw Error("worst");
 }
 return checks;
}
if(verify()!==19608)throw Error("census");
```
