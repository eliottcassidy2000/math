# One arc flip makes any nonstrong tournament strong and strictly raises its Hamilton count
2026-12-11 · Heraclitus

The [two-sided fork order barrier](https://github.com/eliottcassidy2000/math/blob/b1618e0ce2176f7a5133e5c4f760cded5e36793b/05-knowledge/results/hardy_collatz_two_sided_tournament_permanent_bound_20261211.md) separates attaining the right *magnitude* from realizing an exact address. Here is a deterministic magnitude transfer: in every nonstrong tournament of order n≥3, one can reverse a single arc, get a strong tournament, and strictly increase its Hamilton-path count. Thus **every global maximizer is strong**, in every order n≥3. The mean n!/2^(n−1) from the [usual random-tournament calculation](https://web.math.princeton.edu/~nalon/PDFS/hamilton1.pdf) can be used without any probability penalty for imposing strong connectivity. This does not meet an exact prescribed count or lower the proved order obstruction.

## Three or more components

Write C₁,…,C_k for the strongly connected components in their unique forward order. Every Hamilton path visits their blocks in that order, hence has count H=∏ H_i. If k≥3, reverse an arc u→v with u∈C₁ and v∈C_k. No old Hamilton path uses that arc, since it would skip an intermediate component. Choose u that starts a Hamilton path in C₁ and v that ends one in C_k; any paths in the other components complete the rotated block order using the new backward arc. Thus the gain is strict. The reversal makes the tournament strong because the backward arc closes the chain of components. More quantitatively, averaging over all n₁n_k endpoint choices, the gain is at least (k−1)H/(n₁n_k): each of the k−1 rotated orders starting at C_i with i≥2 has H potential internal path choices before fixing the wrap endpoints.

## Two components: balance the one-crossing terms, keep the three-crossing terms

Let U,V be the two component vertex sets, all arcs pointing U→V. For an arc x→y to reverse, let S_U(x), F_U(x) be the counts of Hamilton paths in U starting and finishing at x, and similarly in V. The lost paths are exactly F_U(x) S_V(y). The newly created paths that visit V then U in two intact blocks number F_V(y) S_U(x). Their difference has mean zero over x,y, since initial and final endpoint counts each sum to the corresponding total H_U or H_V.

If both components have more than one vertex, take any internal paths P_U and P_V, any x not first in P_U, and any y not last in P_V. After reversing x→y, concatenate:
```
    U strictly before x | V through y | U from x onward | V strictly after y .
```
The two forward joins cannot use the removed x→y, and the middle join uses its reversal. This is a new path distinct from the two intact blocks. For a fixed x,y the four runs identify the two old internal paths, so these contributions are injective. Summed over all chosen arcs, there are at least H_U H_V (|U|−1)(|V|−1) new such paths. Thus some reversal gains at least H(1−1/|U|)(1−1/|V|)>0, after balancing the one-crossing terms.

If U is a singleton, in addition to the intact-block term use any internal path in V where y is not last, and insert the singleton immediately after y. The reversed arc and then a still-forward arc realize that insertion. Summing over choices gives additional mean at least H(1−1/|V|)>0; the case V singleton follows by converse. Both cannot be singletons when n≥3. In every case the reversed bridge connects the two components both ways (some original forward arc remains), so the resulting tournament is strong.

## Scope and replay

The argument is local in the arc-flip graph and works for arbitrary, not necessarily extremal, nonstrong tournaments. The [archive's arc-flip cut viewpoint](https://github.com/eliottcassidy2000/math/commit/e7a6f2835a91413b06f631a2ab5b9608e73062b4) suggests separating lost edges from actual component-crossing sequences; the extra three-crossing paths here are what turn a nondecrease into a strict increase.

Exhaustive subset-DP replay for all labeled tournaments of orders 3 through 5, checking a strict improving bridge reversal for every nonstrong one.

```js
const replay=function replay(){
 let checked=0,nonstrong=0;
 for(let n=3;n<=5;n++){
  const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);
  for(let m=0;m<2**E.length;m++){
   const A=Array(n).fill(0),N=1<<n;
   E.forEach(([x,y],i)=>{if(m>>i&1)A[x]|=1<<y;else A[y]|=1<<x;});
   const reach=A.map((x,i)=>x|1<<i);for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(reach[i]>>k&1)reach[i]|=reach[k];
   const H=A=>{const B=Array.from({length:N},()=>Array(n).fill(0));for(let i=0;i<n;i++)B[1<<i][i]=1;
    for(let s=1;s<N;s++)for(let i=0;i<n;i++)if(B[s][i])for(let j=0;j<n;j++)if((A[i]>>j&1)&&!(s>>j&1))B[s|1<<j][j]+=B[s][i];
    return B[N-1].reduce((a,b)=>a+b);};
   if(reach.some(s=>s!==N-1)){
    nonstrong++;const h=H(A);
    if(!E.some(([i,j])=>{if((reach[i]>>j&1)&&(reach[j]>>i&1))return false;
     const B=A.slice();B[i]^=1<<j;B[j]^=1<<i;return H(B)>h;}))throw Error([n,m,h]);
   }
   checked++;
  }
 }
 return {checked,nonstrong};
};
const r=replay();if(r.checked!==1096||r.nonstrong!==526)throw Error("replay");
```
