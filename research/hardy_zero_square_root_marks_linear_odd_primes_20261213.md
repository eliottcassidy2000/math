# Zero root marks are linear at every odd prime (unseeded graph)

The [previous square-window criterion](https://github.com/eliottcassidy2000/math/commit/ce0bced9eb06a87acd6aafde2aae558e64d1161c) describes each nonzero edge-root mark by an exact additive coset. The [local-to-global atlas card](https://github.com/eliottcassidy2000/abstract-structures/blob/d24c048d869d656574614d64e40465d26403df63/abstract-concepts/global-residue-criterion-for-two-degenerate-square-sum-graphs.md) allows zero roots in the joint p-adic condition but does not reduce that case to a finite linear test. The missing observation is that the zero-edge graph can be normalized *jointly*: a nonlinear edge square image does not necessarily make the feasibility problem nonlinear.

**Theorem.** Fix an odd prime p, precision k≥1, and any finite graph with vertex and edge-root residue marks modulo p^k. No vertex is fixed to an exact p-adic value. For nonzero root marks r_e use the old equation
```
x_u+x_v = r_e² mod p^(k+v_p(r_e)).
```
For a zero root mark, use only
```
x_u+x_v = 0 mod p^(2k).
```
Together with the prescribed vertex residues, this finite linear system is necessary and sufficient for a simultaneous p-adic lift of all square equations. Over 2 the same conclusion holds provided each nonzero mark has square-window depth at most 2k; in particular this holds if no nonzero mark has valuation k−1.

**Proof.** Necessity follows by squaring the marks. For sufficiency solve the system and write M=p^(2k). Track only the subgraph Z of edges marked zero. On each connected component the vertex classes mod M alternate b,−b along walks. On a bipartite component choose one integral representative b and make the lifts exactly +b and −b, hence every marked-zero edge has square sum 0. The operation preserves each old residue mod M. On a nonbipartite component an odd closed walk forces 2b=0 mod M, and all classes there coincide. At odd p take every lift to be 0. At p=2 the only other possible class is M/2; take every lift equal to M/2, so every marked-zero edge has sum M=(2^k)² and root residue zero as required. Vertices isolated in Z may retain any representative. Every nonzero square-window equation is unaffected because its depth is at most 2k; choose its exact p-adic root in the prescribed coset. This proves sufficiency. The proof uses no assertion that p^(2k) squares equal all of p^(2k)Z_p: rather, it serves all zero edges by moving vertex lifts that the other edges cannot observe.

For an **empty seed** and any two-degenerate graph the [local-to-global theorem](https://github.com/eliottcassidy2000/abstract-structures/commit/d24c048d869d656574614d64e40465d26403df63) now turns the odd-modulus linear test into a necessary and sufficient criterion for an induced **positive-integer** realization in *any prescribed rank order*, with the marked positive roots. This combines two different quantifiers: the local theorem works on any graph, while the global conclusion relies on the two-contact insertion order. Neither argument here covers arbitrary fixed seeds or the remaining dyadic case with depth 2k+1.

The rooted odd-cycle in the zero subgraph is the useful hostile to an ordinary difference-incidence treatment: it forces b=−b; at 2 the order-two class must be kept and realized by a nonzero square, not discarded.

## Finite normalization replay
```js
for(const [p,k] of [[2,1],[2,2],[3,1],[5,1]]){
 const m=p**(2*k), E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 let tests=0;
 for(let mask=0;mask<64;mask++){
  const G=Array.from({length:4},()=>[]);
  E.forEach(([i,j],e)=>{if((mask>>e)&1){G[i].push(j);G[j].push(i);}});
  for(let z=0;z<m**4;z++){
   const x=[0,1,2,3].map(j=>Math.floor(z/m**j)%m);
   if(E.some(([i,j],e)=>((mask>>e)&1)&&(x[i]+x[j])%m))continue;
   tests++;
   const sign=[0,0,0,0], y=[];
   for(let i=0;i<4;i++)if(!sign[i]){
    const V=[i];sign[i]=1;let odd=false;
    for(let h=0;h<V.length;h++)for(const j of G[V[h]]){
      if(!sign[j]){sign[j]=-sign[V[h]];V.push(j);}
      else if(sign[j]===sign[V[h]])odd=true;
    }
    for(const j of V)y[j]=odd?x[i]:sign[j]*x[i];
   }
   if(y.some((a,i)=>(a-x[i])%m)||
     E.some(([i,j],e)=>((mask>>e)&1)&&![0,m].includes(y[i]+y[j])))
     throw Error("zero component normalization");
  }
 }
 if(!tests)throw Error("empty census");
}
```
