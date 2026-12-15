# Comparison-bank optimization factors when each chart carries at most two primes

The [unit-cost three-prime hardness construction](https://github.com/eliottcassidy2000/math/blob/b3cf8369dc8b5827431253f5bccbf7fcc8a6f8a5/research/witt-clock-bundled-comparison-three-prime-unit-cost-hardness.md) needs some charts that carry all three primes. There is an exact polynomial-time boundary: **if each chart carries at most two coefficient primes, arbitrary allowed pairs and arbitrary prime powers are tractable**, even with unboundedly many different primes across the bank. As usual assume the prime-power supports are given. Costs are unit and each whole comparison is available at every required power shared by its endpoints. This is not the separate problem of selecting unequal digit budgets.

For each prime i let n_i be its lowest positive support size. All active power thresholds must be connected by the selected edges in their induced graphs. If the full allowed bank fails any threshold, report infeasible. Otherwise the optimum is
```
sum_i (n_i−1) − sum_(i<j) s_ij.
```
Here s_ij is the maximum number of comparisons among charts carrying both i and j that can be extended to a single-primary optimum for i and also to one for j. Each s_ij is an ordinary unweighted matroid intersection, computed independently of the other prime pairs.

## Single-primary representation

For primary i, write l(v) for its exponent at chart v. Partition allowed edges into layers by the smaller endpoint exponent. In layer k contract the vertices strictly above k to a single vertex (omit that vertex if there are no higher charts); keep the exponent-k vertices. Only edges with minimum exponent k are used at this layer. The single-primary matroid is the direct sum of the graphic matroids of these contracted layers. Its bases have n_i−1 edges: each basis connects its layer to the higher tree, from the highest occupied layer down. Conversely any feasible bank contains such a basis, since its selected edges in each layer connect the contracted layer graph (paths in the support project into those edges). Only occupied exponent levels need to be used. This is the nested-support graphic construction of the [two-prime method](https://github.com/eliottcassidy2000/absolute-shtuka/commit/0c3aca1e323bdd8532509d940e5cccb25f9413a4).

## Sharing decomposes by exact membership type

A common edge of two prime bases must have both endpoints in the type ij (carry i and j, and no others). Distinct types ij and ik are disjoint before any contraction. Inside any one layer for i they can meet only at the one contracted high vertex. A union of forests supported in graphs meeting at only one vertex cannot have a new cycle. Therefore common independent sets computed for different prime pairs remain jointly independent in each single-prime matroid. This is exactly where the at-most-two-memberships hypothesis enters.

For the lower bound, take one primary basis inside any feasible bank. An edge belongs to at most two bases, so the savings in their union are the sum of common edges over the prime pairs, at most sum s_ij. For the upper bound, solve each pair's independent-set intersection, unite its agreements in every primary matroid, and extend them to bases. These extension choices exist by the layer argument. The union meets the lower bound because it saves at least the chosen agreements (and could not save more by the lower bound). This also constructs an optimal read bank.

For a complete allowed menu and squarefree orders, each s_ij is max(0, |S_i intersect S_j|−1), recovering [the intersection-cycle formula](https://github.com/eliottcassidy2000/math/blob/45a36a313921b4dedafc649a900bfd1ebd602ba4/research/witt-complete-comparison-squarefree-three-prime-exact-budget.md). The reduction does not extend merely by allowing one vertex to appear in three types: then an edge can be credited to three bases and different agreement blocks need not be wedged only at the contracted high vertex. This is a computational boundary in selecting local comparison reads, not a theorem about the Lean caller or the polynomial hierarchy.

The following small independent check compares the formula to exhaustive bank selection on 60 feasible random instances with restricted allowed pairs and levels up to three. Enumeration here verifies the formula; the exact algorithm above uses polynomial-time matroid intersection instead.

```js
function replay(){
let seed=813,ok=0;
const rand=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12;
const pop=x=>{let n=0;while(x){x&=x-1;n++;}return n;};
for(let it=0;it<80;it++){
 const n=3+rand()%4,m=3+rand()%2,S=Array.from({length:n},()=>{const a=new Uint8Array(m),i=rand()%m,j=rand()%m;a[i]=1+rand()%3;if(rand()%3)a[j]=1+rand()%3;return a;});
 const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(rand()%5)E.push([i,j]);
 const cond=[];let base=0;
 for(let c=0;c<m;c++){
  const active=S.filter(v=>v[c]).length;base+=Math.max(0,active-1);
  for(let k=1;k<=3;k++){const verts=Array.from({length:n},(_,i)=>i).filter(i=>S[i][c]>=k);if(verts.length>1)cond.push([c,k,verts]);}
 }
 const U=(mask,cond,check)=>cond.every(([c,k,vs])=>{
  const p=Array.from({length:n},(_,i)=>i);function f(i){return p[i]===i?i:(p[i]=f(p[i]));}
  if(!check){const high=vs.filter(i=>S[i][c]>k);for(const i of high)p[f(i)]=f(high[0]);}
  for(let e=0;e<E.length;e++)if(mask>>e&1){const [a,b]=E[e],v=Math.min(S[a][c],S[b][c]);if(check?v<k:v!==k)continue;
    if(!check&&f(a)===f(b))return false;p[f(a)]=f(b);
  }
  return !check||vs.every(i=>f(i)===f(vs[0]));
 });
 const full=(1<<E.length)-1;if(!U(full,cond,true))continue;
 let exact=E.length;for(let v=0;v<=full;v++){const p=pop(v);if(p<exact&&U(v,cond,true))exact=p;}
 let saved=0;for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
 const P=E.map(([a,b],k)=>[a,b,k]).filter(([a,b])=>S[a][i]&&S[a][j]&&S[b][i]&&S[b][j]).map(x=>x[2]);
 let a=0;for(let s=0;s<1<<P.length;s++){const c=pop(s);if(c<=a)continue;const mask=P.reduce((m,e,k)=>m+((s>>k&1)<<e),0);if(U(mask,cond.filter(x=>x[0]===i||x[0]===j),false))a=c;}
 saved+=a;
 }
 if(exact!==base-saved)throw Error([S,E,exact,base,saved]);ok++;
}
return ok;
}
console.log(replay());
```
