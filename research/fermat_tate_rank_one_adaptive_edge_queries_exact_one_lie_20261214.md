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

## Partial support: the exact extra cost of pendant bits

For a known rank-one target whose binary support has size t in ambient rank g, put z=g−t. Among the t supported vertices the ambiguity is a complete-graph cut; each of the z outside vertices contributes an independent bit, read by any incident supported–outside edge. Outside–outside edges are zero. Thus the allowed query model, ignoring redundant choices, is K_t with z pendant edges attached to the reference root. This uses the rank-one cut description of [Hadamard's noisy bank](https://github.com/eliottcassidy2000/math/commit/bf4e4d91883e2d9858bc8dd02e23858e1f0e9925).

For g≥2 the exact one-lie cost is again g+k, but the least k now satisfies
```
k ≥ z,       t−1 ≤ 2^(k+1) − 2^(z+1) − (k−z).
```
Visible erasures still add exactly their budget. This is not the sum of separately optimal recovery budgets; for (g,t)=(5,3) it is eight reads instead of nine.

**Lower bound by closure capacity.** Follow the all-zero transcript and build a spanning forest by keeping each query that merges components. The others are closures (including repetitions in the multigraph). If the j-th closure is asked while the graph has c components, exactly g−c+j questions have then been asked. Let L_j be the number of previously *bridging* forest edges on the path it closes. Counterfactually reply one at this closure after the same preceding zeros. The all-zero cut fits using its lie now. Also, for each of these L_j bridges, the cut across that bridge fits: it takes a single earlier lie on that bridge and its new reply is truthful. Each choice has 2^(c−1) variants by independently flipping the old connected components. These distinct alternatives need at least c−1+ceil(log₂(L_j+1)) further binary answers, so L_j≤2^(k+1−j)−1. This argument depends on the physical edge restriction, unlike the ordinary transcript bound.

On the actual zero branch the final graph must be connected and bridgeless; otherwise some nonzero cut could be concealed by at most one lie. Each pendant therefore needs its own closure of capacity one, at one of the first k closure slots. To maximize the capacity available for core forest edges, reserve the last z positive-capacity slots for those pendant closures. The sum of the remaining capacities is 2^(k+1)−2^(z+1)−(k−z). It must cover the t−1 core forest edges. This proves both inequalities.

**Matching upper bound.** Read an entire spanning tree first: the pendant edges plus a bouquet of core paths with the same capacity partition as above, using at most k−z core groups. Check the core closures in that order, then repeat each pendant edge once. The first odd cycle reveals that the lie was in that group's edges; bisection finds it, and all other tree readings are correct. A pendant disagreement is a length-two cycle and needs just one truthful repeat. In either case stop buying further checks. A closure at index j leaves at most k+1−j extra queries, exactly the capacity used in the construction. If all checks pass, the tree readings are true. This meets the bound. At full support z=0 it gives the same slope as [Hadamard's concurrent all-rank path-prefix proof](https://github.com/eliottcassidy2000/math/commit/e451facd498a5a3bf2300b14a69d1645e17423f4), but the reserved pendant slots are necessary when the support is partial.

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

## Partial-support replay

Checks 57,784 runs at g=2,…,9 across every nonempty support size, cut, and single-lie position through the promised budget. Variables are numbered in support-first order, which loses no query options.

```js
function budget(g,t){const z=g-t;let k=z;while(t-1>2**(k+1)-2**(z+1)-(k-z))k++;return k;}
function solve(g,t,x,bad){
 const z=g-t,k=budget(g,t),C=[],r=new Uint8Array(g);let at=1,q=0;
 const read=(a,b)=>(((x>>a)^(x>>b))&1)^Number(++q===bad);
 for(let j=1;at<t;j++){
  const m=Math.min(t-at,2**(k+1-j)-1),V=[0,...Array.from({length:m},(_,i)=>at+i),0],Y=[];
  for(let i=0;i<m;i++)Y.push(read(V[i],V[i+1]));
  C.push([V,Y]);at+=m;
 }
 const P=Array.from({length:z},(_,i)=>read(0,t+i));
 let found=false;
 for(const [V,Y] of C){
  const m=Y.length;if(found)continue;
  Y.push(read(V[m],0));
  if(Y.reduce((a,b)=>a^b,0)){
   let l=0,h=m;while(l<h){
    const mid=(l+h)>>1;
    if(read(V[l],V[mid+1])!==Y.slice(l,mid+1).reduce((a,b)=>a^b,0))h=mid;else l=mid+1;
   }
   Y[l]^=1;found=true;
  }
 }
 for(let i=0;i<z&&!found;i++)if(read(0,t+i)!==P[i]){P[i]=read(0,t+i);found=true;}
 for(const [V,Y] of C)for(let i=0;i<V.length-2;i++)r[V[i+1]]=r[V[i]]^Y[i];
 for(let i=0;i<z;i++)r[t+i]=P[i];
 if(q>g+k||r.some((v,i)=>v!==(x>>i&1)))throw Error([g,t,x,bad,q]);
}
let tests=0;
for(let g=2;g<=9;g++)for(let t=1;t<=g;t++)for(let x=0;x<2**g;x+=2)for(let f=0;f<=g+budget(g,t);f++){
 solve(g,t,x,f);tests++;
}
console.log(tests);
```
