# Thinned signed Pascal banks have polynomial-time certificates at every precision

[Euclid's endpoint compression](https://github.com/eliottcassidy2000/math/blob/b11f39cc17d57e4f4d0d8cd7479a2be0daa5421e/research/gilbreath_dyadic_all_precision_endpoint_certificate_20261214.md) shows that on a binary-disjoint layer bank all higher supports are covered by their endpoint pairs. [Ramanujan's converse](https://github.com/eliottcassidy2000/math/blob/f296ec36acf0632b0cac76e024a5f792f36e8978/research/ramanujan_gilbreath_dyadic_endpoint_compression_all_precisions.md) characterizes this valuation preservation. The remaining pair graph need not be bipartite, but it is always the **comparability graph of a partial order**. Thus exact weighted, known-board certificates are polynomial-time at every precision on these banks, by a different flow argument than mod-32 on all layers.

## Transitivity from the absent singleton

Work modulo 2^m with m≥4, even signed sources 2w and any reference signs on the common binary-disjoint layer bank (off-bank signs flat). Use v=v_2 with v(0)=∞. At gate g let p_g be the valuation of the signed wall-to-gate prefix, and let s_g be the minimum valuation among the signed suffixes of the chosen source masks. The same prefix and bridges serve all source masks. Let b_gh be the bridge valuation, for g strictly earlier than h in backward order. After removing every forced singleton, the condition at every surviving h is
```
p_h+s_h ≥ m−2.
```
Orient a nonzero pair from g to h in chronological layer order; its test is
```
p_g+b_gh+s_h ≤ m−4 .
```
These statements follow from the factors 4 and 8 in the transport. When g→h and h→k are both pairs, p_h,s_h are finite. Add the two inequalities and subtract the absent singleton at h. This gives p_g+b_gh+b_hk+s_k≤m−6. For binary-disjoint gaps the signed bridge valuation equals the flat valuation, and merging two bridges cannot increase the sum of valuations, by Euclid's result. Hence g→k is also a pair, and in fact would be visible two bits earlier if the same reference and gates were used. The time-order orientation is acyclic and transitive, hence is the strict order of a poset. The argument is valid for one or many source masks by the common-minimum convention for suffix valuations.

Iterating along a chain of r pair edges gives p_g+b_gk+s_k≤m−2−2r. Consequently the poset height is at most floor(m/2). This recovers bipartiteness at mod 16 and mod 32 for the thinned bank, but permits triangles at mod 64.

## Exact weighted computation

After the forced cost, any unread set must be an antichain, by the endpoint theorem and transitivity. For unit costs the minimum further reads is the number of surviving gates minus the largest antichain size. For integer gate costs c(v), replace v by an antichain of c(v) twins, each comparable to all twins of every comparable original gate. An optimal antichain in the clone poset may include all or none of each twin class, so its cardinality is exactly the maximum unread weight. By [Dilworth's decomposition theorem](https://doi.org/10.2307/1969503), this is total clone mass minus the maximum matching of the split comparability graph. There is no need to expand large weights: put capacity c(v) on each source-to-left and right-to-sink edge, and unrestricted capacity from left g to right h for each g<h. The maximum flow is exactly the extra minimum read cost. It prices chains, not an ordinary matching on the original nonbipartite gate graph.

## Mod 64 triangle inside the minimal dyadic bank

For N=31, available layers are 15,23,27,29,30. With all reference signs flat, take gauged half-source w_3=w_15=1, w_19=3, all others zero, and allow just g=(15,3), h=(27,15), k=(30,15) to vary. The signed singleton valuations are 7,6,6, so none is forced mod 64, but their pair valuations (gh,hk,gk) are 5,5,3. Thus the surviving graph contains a triangle and needs two unit reads; the bipartite matching on the original graph would only pack one pair. The split-poset flow instead has value two. This is a legitimate weighted frozen example in the same thinned bank, not an actual-prime alias.

```js
const N=31,w=Array(N+1).fill(0n);w[3]=1n;w[15]=1n;w[19]=3n;
const C=(n,j)=>{if(j<0||j>n)return 0n;let x=1n;for(let i=1;i<=j;i++)x=x*BigInt(n-i+1)/BigInt(i);return x;};
const v=n=>{if(!n)return Infinity;let r=0;while(!(n&1n)){n>>=1n;r++;}return r;};
const G=[[15,3],[27,15],[30,15]].map(([a,j])=>({a,j,P:C(a,j),S:w.reduce((s,u,i)=>s+u*C(N-a,i-j),0n)}));
const sing=G.map(g=>v(4n*g.P*g.S)),edges=[];
for(const [i,j] of [[0,1],[1,2],[0,2]]){const g=G[i],h=G[j];edges.push(v(8n*g.P*C(h.a-g.a,h.j-g.j)*h.S));}
if(sing.some(i=>i<6)||edges.join()!=="5,5,3")throw Error([sing,edges]);
console.log({singleValuations:sing,pairValuations:edges});
```
