# The carry kernel of a bipartite diameter-four Moore marking

Work conditionally in the [balanced Moore-57 support model](https://github.com/eliottcassidy2000/math/blob/4e9fe245e817e5e810066aab472bf02dec2ceedb/research/moore57-balanced-matchings-two-carry-parity-gate.md). Let H be one connected bipartite mixed component of diameter exactly four, with shores U,V. Choose a distance-four pair in U. Let U_* be the vertices of U adjacent to every vertex of V.

**Exact local binary kernel.** If |V| is even, the kernel is zero. If |V| is odd, its vectors are exactly the unions of all edges incident to an even subset of U_*. In particular the kernel is zero if |U_*|≤1 or if this component has no four-cycle. This extends the [diameter-four tree carry test](https://github.com/eliottcassidy2000/math/blob/89241c25558d1ffd8a0766f2a04982c2be070f48/research/heraclitus_moore57_spanning_tree_two_carries_and_spanning_double_star_veto.md) to components with cycles, and identifies the only exceptional form allowed by the no-common-neighbor equations.

## Proof

For the exchange digit z on the edges, put d_i=Σ_j z_ij in F₂. The edge equations read z_ij=d_i+d_j (bipartiteness gives no common neighbor on an edge). A nonedge with no common neighbor is a pair at distance at least three; its incident bits agree. If a,b is the chosen distance-four pair in U, they therefore have a common incident bit τ. Every v∈V has odd distance from a and b, and cannot be adjacent to both since a,b are distance four. Thus every vertex of V has d_v=τ. Every nonuniversal u∈U misses some v, hence likewise has d_u=τ. The chosen a and b are nonuniversal. At a, every incident edge digit is now τ+τ=0; consequently τ=0.

Only the incident digits on U_* can now be nonzero. On all edges out of u∈U_* the digit is precisely d_u. The incidence equation there is d_u=|V|d_u. At every v∈V the condition is that Σ_(u∈U_*) d_u=0. These conditions are sufficient too: a universal vertex has distance at most two from all vertices of H, so no far equation ever touches it. This proves the classification. If the opposite shore also contains a distance-four pair, no vertex of U can be universal, since it would give that pair a common neighbor. Finally, |U_*|≥2 produces a four-cycle because |V|≥2.

This is a genuine kernel exception, not an artifact of the proof. Take U={a,b,c,d}, V={x,y,z}, a adjacent only to x and b only to y, and c,d universal. Its diameter is four and the six edges incident to c and d have digit one in the nonzero kernel vector. This is an abstract support satisfying these equations, not a claimed Moore marking.

## New pendant-arm veto in diameter four

Suppose the bipartite component has a pendant arm with consecutive degrees 1,2,2 before the fourth vertex. If its leaf lies in V, at most its sole neighbor can be universal in U. If its leaf lies in U, the next vertex lies in V and has only two neighbors, one the nonuniversal leaf, so again |U_*|≤1. Hence both carry digits vanish: apply the kernel first to e mod 2 and then to e/2 mod 2. Routes involving another component are clean on both legs and do not affect these local equations.

Each mixed exchange is therefore in {4,8,12}. Its signed correlation numerator over 7 is nonzero mod 7. The two first edge route equations modulo 7 then read x₁+s x₂=0 and x₂+s x₁+t x₃=0, where s,t are the appropriate clean signs of magnitude one. As in the [diameter-five pendant test](https://github.com/eliottcassidy2000/abstract-structures/blob/46dbcea8c913dcfece5be405411c614368ec6dbb/abstract-concepts/moore57-spanning-double-star-local-carry-closure.md), cancellation forces x₃=0, impossible. Thus this arm is excluded in every bipartite mixed component of diameter at least four, including the previously separate diameter-four cyclic case. It is not an obstruction to every bipartite component or a Moore graph nonexistence proof.

The [Hoffman–Singleton original paper](https://www.mathpuzzle.com/MAA/29-HoffmanSingleton/Venn%20Diagrams/ibmrd0405H.pdf) supplies the Moore parameter context. It does not imply the marked-support calculation. The older [Gilbreath overlap note](https://github.com/eliottcassidy2000/math/blob/bede9baa80f33dd050d7ebd7c4447c6f371731c1/research/gilbreath-pascal-overlap-pooling-next-digit.md), imported by the two-carry source, keeps the relative address of both routes; here the universal vertices are exactly the labels that the far transport cannot see.

## Exact small replay

Enumerate labeled bipartite incidence matrices with both shores up to four in the displayed cases. For every diameter-four graph, enumerate the incident digit assignments, recover edge digits, and verify the full kernel size and support.

```js
function pc(x){let b=0;for(;x;x&=x-1)b^=1;return b;}
function verify(a,b,G){
 const n=a+b,INF=99,D=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j?0:INF)),E=[];
 for(let i=0;i<a;i++)for(let j=0;j<b;j++)if((G>>(i*b+j))&1){D[i][a+j]=D[a+j][i]=1;E.push([i,a+j]);}
 for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)D[i][j]=Math.min(D[i][j],D[i][k]+D[k][j]);
 if(Math.max(...D.flat())!==4)return 0;
 const univ=[];let side=-1;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(D[i][j]===4)side=i<a?0:1;
 if(side===0){for(let i=0;i<a;i++)if(D[i].slice(a).every(x=>x===1))univ.push(i);}
 else for(let i=a;i<n;i++)if(D[i].slice(0,a).every(x=>x===1))univ.push(i);
 const odd=(side===0?b:a)%2, expected=odd?2**Math.max(0,univ.length-1):1;
 let got=0;
 for(let v=0;v<1<<n;v++){
  const d=(k)=>(v>>k)&1;
  if(D.some((L,i)=>L.some((x,j)=>x>=3&&d(i)!==d(j))))continue;
  let reconstruct=0;
  for(const [i,j] of E)if(d(i)!==d(j))reconstruct^=(1<<i)^(1<<j);
  if(reconstruct!==v)continue;
  got++;
  if(v&&(!odd||Array.from({length:n},(_,i)=>i).some(i=>d(i)&&!univ.includes(i))||pc(v)))throw Error([a,b,G,v]);
 }
 if(got!==expected)throw Error([a,b,G,got,expected]);
 return 1;
}
let tally=[];for(const [a,b] of [[2,3],[3,3],[4,3],[4,4]]){
 let count=0;for(let G=0;G<1<<(a*b);G++)count+=verify(a,b,G);tally.push(count);
}

if(String(tally)!=="6,72,822,16032")throw Error(tally);
```
