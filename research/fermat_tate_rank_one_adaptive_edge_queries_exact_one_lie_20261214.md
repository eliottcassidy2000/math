# The exact adaptive one-lie budget for a full-support dyadic cut

In the [rank-one dyadic top-layer model](https://github.com/eliottcassidy2000/math/commit/bf4e4d91883e2d9858bc8dd02e23858e1f0e9925), a full-support reduced target yields an unknown binary cut on g labeled vertices. Subtract a known reference edge matrix; an allowed scalar query is then x_i XOR x_j on an actual edge. The unknown x is taken modulo the all-ones vector. This is a physical edge read, not an arbitrary parity of edges or a pointwise root label.

**Exact result.** For g≥2, one adversarial false reply requires exactly
```
W(g)=g+k,   k=min {k≥0 : g≤2^(k+1)−k−1}.
```
Equivalently, W is the smallest budget satisfying the binary one-lie transcript inequality. Visible erasures add exactly one query per erasure. This extends the exact [K5 strategy](https://github.com/eliottcassidy2000/abstract-structures/commit/d29a5897d517b023bbfde25a9c7aaf0b4a162676) and the [nearly sharp single-cycle strategy](https://github.com/eliottcassidy2000/abstract-structures/commit/285cdb5141fa3e3dd3e50fa534a90a9c112e3fca). In particular K5 costs 7, K8 costs 11, K9 costs 12 and K12 costs 15. At K12 using a single spanning cycle and then bisection would use 16.

## Lower bound

Pad to W queries if necessary. For a fixed cut, there are W+1 different answer transcripts: all true, or first and only false at each possible position. They differ at the first position where the adversary's choices differ even though later queried edges depend on the transcript. Distinct cuts must have disjoint transcript sets. There are 2^(g−1) cuts, so 2^(g−1)(W+1)≤2^W. Substituting W=g+k gives the stated condition. If up to e erasures are allowed as well, the adversary can erase the first e queries, after which the same unconditioned one-lie problem remains.

## Matching strategy using only physical edges

Fix a root and divide the g−1 other vertices into batches of sizes L_j≥1. Choose each size within the shrinking capacity
```
L_j ≤ 2^(k+1−j)−1,   j=1,…,k
```
until the total is g−1. The capacities sum to 2^(k+1)−k−2, exactly what the lower bound allows. In batch j ask the L_j edges of a path starting at the root and visiting all batch vertices, then ask its closing edge back to the root. A singleton batch repeats its single edge. The correct XOR of the cycle answers is zero.

If parity is even, every answer in this cycle is true: there can be at most one lie over the whole experiment. Decode its vertices relative to the root and continue. If all cycles are even, at most g−1+k reads suffice. If cycle j is odd, the lie has already been spent. The XOR of any contiguous arc is the truthful edge between its two endpoints; query that edge to test whether the unique bad answer lies on that arc. Bisection locates it in at most ceil(log₂(L_j+1)) reads. Correct that answer and decode the current batch. The remaining vertices can now be read individually against the root, without buying their closure checks.

That branch costs at most g−1+j+ceil(log₂(L_j+1))≤g+k. Thus each later cycle is smaller precisely because the earlier closure queries have already spent part of the worst-case budget. Reissue an erased question immediately, adding at most e reads without altering the nonerased transcript. This proves the exact cost.

The result concerns only the full-support rank-one ambiguity and one global lie. It does not identify the optimum for higher rank, larger lie budgets, or other read models. Because the retained observable is a cut, the proof applies to any binary cut-reading problem with access to every edge of the complete graph.

## Exact replay

Checks all hidden cuts for g=2,…,10 and every possible single-lie position up to the promised worst-case budget, including no lie: 13,272 runs.

```js
function budget(n){let k=0;while(2**(k+1)<n+k+1)k++;return k;}
function solve(n,x,bad){
 const k=budget(n),found=new Uint8Array(n);let at=1,calls=0;
 function read(a,b){return (((x>>a)^(x>>b))&1)^Number(++calls===bad);}
 for(let j=1;at<n;j++){
  const ell=Math.min(n-at,2**(k+1-j)-1);if(ell<=0)throw Error('capacity');
  const V=[0,...Array.from({length:ell},(_,i)=>at+i),0];
  const Y=Array.from({length:ell+1},(_,i)=>read(V[i],V[i+1]));
  if(Y.reduce((a,b)=>a^b,0)){
   let l=0,r=ell;
   while(l<r){
    const mid=(l+r)>>1,t=Y.slice(l,mid+1).reduce((a,b)=>a^b,0);
    if(read(V[l],V[mid+1])!==t)r=mid;else l=mid+1;
   }
   Y[l]^=1;
   for(let i=0;i<ell;i++)found[V[i+1]]=found[V[i]]^Y[i];
   at+=ell;
   while(at<n){found[at]=read(0,at);at++;}
   break;
  }
  for(let i=0;i<ell;i++)found[V[i+1]]=found[V[i]]^Y[i];
  at+=ell;
 }
 if(calls>n+k||found.some((v,i)=>v!==(x>>i&1)))throw Error([n,x,bad,calls]);
}
let tests=0;
for(let n=2;n<=10;n++)for(let x=0;x<2**n;x+=2)for(let l=0;l<=n+budget(n);l++){solve(n,x,l);tests++;}
console.log(tests);
```
