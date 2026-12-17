# All cyclic tournament simplex fibers at odd prime powers

The [prime-cube census](https://github.com/eliottcassidy2000/math/blob/a7bd8ca4ed21c3035fe4ac301634b1c908043f4c/research/circulant-tournament-prime-cube-exact-simplex-metric-fibers.md) resolves three cyclotomic packets, and the [single-packet criterion](https://github.com/eliottcassidy2000/math/blob/77a9b3a3b2bbb4a101e1fde333176e3c36fbab29/research/circulant-tournament-single-packet-reversal-exact-prime-power-census.md) works at any depth. The full arbitrary-flip classification is a graph. In particular every metric fiber has power-of-two size, and every ambiguity reverses whole **valuation shells** of positions, even when individual sign words in the noncentral cosets are mixed.

Let n=p^e for p odd. An odd sign chart f has f(0)=0 and f(x)∈{−1,1} elsewhere. Define E_k to average in each coset modulo p^k, and P_k=E_k−E_(k−1). Write f_j for f supported on the shell ν_p(x)=j−1, with zero elsewhere, for j=1,…,e. Build a graph on the e indices by joining j<k iff P_k f_j≠0. Equivalently, in at least one parent coset modulo p^(k−1) belonging to shell j, the child means modulo p^k are not all equal.

**Theorem.** All labelled charts with the same simplex metric are obtained by choosing a sign on each graph component and multiplying all shell entries of that component by its sign. Thus a graph with c components gives exactly 2^c charts (2^(c−1) after global converse). Exactly one orientation read on any shell from each component suffices, and c binary reads are necessary without a converse mark, even adaptively.

## Parity prevents a partial shell reversal

The [cyclotomic metric inversion](https://github.com/eliottcassidy2000/math/blob/4d4698222610e6ce35fce7481c81f806a3ac7833/research/circulant-tournament-simplex-metric-rigidity-prime-and-prime-square.md) says a chart g with the same metric satisfies P_k g=ε_k P_k f for signs ε_k. Every packet here is nonzero: the mean on the centered parent is zero, but any noncentral child of that parent contains an odd number of signs. Put h=(f+g)/2 and d=(f−g)/2. At any nonzero position exactly one of h,d is a unit sign and the other is zero. At each level k one of h and d has zero P_k packet.

On any noncentral parent coset, every child has odd cardinality. The sums of h and d on each such child have opposite parity because h+d=f has an odd sum there. The function whose P_k packet vanishes has all child averages equal to its parent average; its parent sum is p times its child sum. Therefore the parity of the d-sum is inherited unchanged by **every** child, whether it is d or h whose packet vanishes. Iterate this rule down to the singletons.

On the centered parent, both h and d have mean zero by antisymmetry. At depth k, if ε_k=+1 then P_k d=0, so every noncentral child starts with even d-sum; if ε_k=−1 then P_k h=0 and every noncentral child starts with odd d-sum. The noncentral inheritance rule now propagates this bit to every leaf in those child cosets. Their union is exactly shell k. Thus g equals ε_k f on shell k, as claimed.

## The component test

For k<j, P_k f_j=0: the shell is contained in the centered coset and has total zero. For k≥j, P_k f_j is supported in shell j. Hence in the equation P_k g=ε_k P_k f, a proposed radial sign change gives the sum of (ε_j−ε_k)P_k f_j over j≤k. These functions for different j have disjoint supports and cannot cancel. The equation holds precisely when indices joined by an edge have the same sign. Distinct sign choices on components give distinct charts because all shells are nonempty. Exact labelled metric reads recover the graph by any witness realization; the graph is invariant under those shell sign changes. This is a marked phase-recovery statement, not an unlabelled isomorphism result or a Mondrian seam.

## Replay
```js
for(const [p,e] of [[3,1],[3,2],[3,3],[5,2]]){
 const n=p**e,m=(n-1)/2,M=new Map();
 for(let z=0;z<2**m;z++){
  const f=Array(n).fill(0);for(let i=1;i<=m;i++){f[i]=z>>(i-1)&1?1:-1;f[n-i]=-f[i];}
  const parent=Array.from({length:e},(_,i)=>i),find=i=>parent[i]===i?i:find(parent[i]);
  for(let k=2;k<=e;k++){
   const v=p**k,u=v/p,A=Array(v).fill(0);
   f.forEach((x,i)=>{A[i%v]+=x;});
   for(let i=1;i<u;i++){
    let r=i,j=0;while(r%p===0){r/=p;j++;}
    if(A.some((x,b)=>b%u===i&&x!==A[i]))parent[find(j)]=find(k-1);
   }
  }
  const c=new Set(parent.map((_,i)=>find(i))).size;
  const K=Array.from({length:m},(_,j)=>f.reduce((s,x,i)=>s+x*f[(i+j+1)%n],0)).join();
  const a=M.get(K)??[0,2**c];if(a[1]!==2**c)throw Error('different graph fiber size');
  ++a[0];M.set(K,a);
 }
 for(const [observed,predicted] of M.values())if(observed!==predicted)throw Error([p,e,observed,predicted]);
}
```
