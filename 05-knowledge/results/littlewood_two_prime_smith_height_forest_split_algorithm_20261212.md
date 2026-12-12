# Exact two-prime Smith-height optimization on an arbitrary forest

For the [common Smith-center order](https://github.com/eliottcassidy2000/math/commit/da756ad8d6d931a5bdbdf2b8afd3ea95947ddcd1), consider two primes p,q with every cap at depth one. Coalesce identical target pairs, and form the simple bipartite graph G whose edges are occupied CRT pairs. [Gauss](https://github.com/eliottcassidy2000/math/commit/f8e0d8e2eeeded5f118f07831a4fe094358130f8) and [Riemann](https://github.com/eliottcassidy2000/math/commit/d3ca8c9df685d515858e9019d0e6f5506761b3fe) independently characterized the zero-excess shape as a caterpillar forest. Gauss gave the equivalent weighted splitting problem, and Riemann solved a special degree-two class via trails. Here is an exact polynomial algorithm for the **entire weighted excess on any forest**, with no degree bound and no requirement that it already be a caterpillar.

## From exponents to a forest of split copies

For an edge order write R_v for the number of contiguous runs of edges incident to residue v. Put w_v=log p on the p-side and w_v=log q on the q-side. The log height in the common diagonal frame is
```
2 Σ_v w_v R_v − log p − log q.
```
Each coordinate costs one level for the initial depth-one mark and two levels for each change of residue. An edge order splits each residue into one copy per incident run. The new graph is a caterpillar forest: intervals are the successive edge positions of the copies, so the graph is a triangle-free interval graph. For a direct proof of the last assertion, an induced cycle of length ≥4 is impossible since the interval ending first has its two cycle-neighbors meeting at its endpoint. In a tree, a vertex with three nonleaf neighbors is likewise impossible: their disjoint intervals each have to leave its interval to meet another vertex of its own side, and only two endpoints are available. Conversely write the edges along a caterpillar's spine in order, inserting the leaf edges at each visited spine vertex. Each copy is then contiguous. This is the classical [interval representation](https://doi.org/10.4064/fm-51-1-45-64) in a depth-one CRT setting.

Thus minimize the total price of all copies after partitioning each original vertex's incident edges among nonempty copies, subject to the resulting components being caterpillars. The original local lower bounds are recovered when every vertex costs exactly one copy. This equivalence is valid for cyclic graphs too; the algorithm below uses that G is a forest, so splitting cannot produce a cycle. Indeed a cycle in the split graph would map to a closed trail of distinct original edges.

## A two-bit tree separator

Root each original component. A copy carrying an edge endpoint is either a singleton (bit 0) or has degree at least two (bit 1). Store four subtree costs at v: prescribe the bit p on the parent side of the parent edge, and the bit b of v's copy on that edge. On each child edge independently try the local bit and the child's bit and add the corresponding child subtree cost.

Only two tallies are needed before choosing the actual groups at v:

- L = number of incident edges whose local copy is prescribed nonsingleton and whose other endpoint is a singleton;
- I = number of incident edges whose local copy is prescribed nonsingleton and whose other endpoint is nonsingleton.

All remaining edges occupy their own singleton copies. A nonsingleton copy can touch at most two nonsingleton neighbors, precisely the caterpillar condition on a tree. Consequently the minimum number of nonsingleton copies is
```
g=0 when L+I=0;
g=max(1,ceil(I/2)) otherwise, provided 2g≤L+I.
```
If the provision fails there is no feasible grouping. Sufficiency is constructive: pair the I heavy edges, and if an odd heavy edge remains give it a light edge; when I=0 start a group with two light edges. Place any surplus light edges in existing groups. A parent edge prescribed nonsingleton can lie in whichever one of those groups contains it, so there is no unrecorded interface restriction.

The cost at v is w_v(deg(v)−L−I+g). Accumulate the child choices by a two-dimensional min-plus table for (L,I), then incorporate the parent edge's flags if present. There are O(deg(v)²) tally states and O(deg(v)) child stages. Thus O(Σ_v deg(v)³) operations yield the exact optimum for arbitrary positive weights; reconstruction follows by keeping predecessor choices and then ordering the resulting caterpillars. The constants log p, log q need not be rounded: one may compare candidate costs by comparing the corresponding integer prime products. This tractable forest case is compatible with hardness of common ordering in general.

## Replay

For all 511 nonempty subgraphs of the labeled 3×3 bipartite graph, compare the zero-excess criterion with direct minimum path cost over edge permutations. For all 327 forests among them, compare the full weighted split optimum for three weight pairs, 981 exact comparisons. As a concrete nonzero forest case, the subdivided three-arm star pays one extra copy at whichever prime is cheaper: split either the center or one of its three degree-two neighbors, according to their side.

```js
function brute(E,w){
 const n=E.length,D=Array.from({length:1<<n},()=>Array(n).fill(Infinity));
 for(let i=0;i<n;i++)D[1<<i][i]=w[E[i][0]]+w[E[i][1]];
 for(let S=1;S<1<<n;S++)for(let i=0;i<n;i++)if(Number.isFinite(D[S][i])){
  for(let j=0;j<n;j++)if(!(S>>j&1)){
   const cost=(E[i][0]!==E[j][0]?w[E[j][0]]:0)+(E[i][1]!==E[j][1]?w[E[j][1]]:0);
   const T=S|1<<j;D[T][j]=Math.min(D[T][j],D[S][i]+cost);
  }
 }
 return Math.min(...D[(1<<n)-1]);
}
function treeDP(G,w){
 const seen=new Set();
 function visit(v,parent){
  seen.add(v);
  const children=G[v].filter(x=>x!==parent).map(x=>visit(x,v));
  const N=G[v].length,L=N+1;
  let H=new Map([[0,0]]);
  for(const child of children){
   const T=new Map();
   for(const [key,cost] of H)for(let b=0;b<=1;b++)for(let c=0;c<=1;c++){
    const q=key+(b?(c?1:L):0), val=cost+child[b][c];
    T.set(q,Math.min(T.get(q)??Infinity,val));
   }
   H=T;
  }
  const evalState=(p,b,root=false)=>{
   let best=Infinity;
   for(const [key,cost] of H){
    const l=Math.floor(key/L)+(b&&!p?1:0),i=key%L+(b&&p?1:0);
    const copies=l+i?Math.max(1,Math.ceil(i/2)):0;
    if(2*copies<=l+i)best=Math.min(best,cost+w[v]*(N-l-i+copies));
   }
   return best;
  };
  if(parent<0)return evalState(0,0,true);
  return [0,1].map(p=>[0,1].map(b=>evalState(p,b)));
 }
 let total=0;
 for(let v=0;v<G.length;v++)if(G[v].length&&!seen.has(v))total+=visit(v,-1);
 return total;
}
let graphs=0,forestChecks=0;
for(let S=1;S<512;S++){
 const E=[],G=Array.from({length:6},()=>[]);
 for(let i=0;i<9;i++)if(S>>i&1){
  const x=(i/3)|0,y=3+i%3;E.push([x,y]);G[x].push(y);G[y].push(x);
 }
 let forest=true;const seen=new Set();
 function dfs(v,p){if(seen.has(v)){forest=false;return;}seen.add(v);for(const j of G[v])if(j!==p)dfs(j,v);}
 for(let i=0;i<6;i++)if(G[i].length&&!seen.has(i))dfs(i,-1);
 const zero=forest&&G.every(a=>a.filter(v=>G[v].length>1).length<=2);
 for(const [x,y] of [[1,1],[2,3],[5,2]]){
  const w=[x,x,x,y,y,y],base=w.reduce((s,z,i)=>s+(G[i].length?z:0),0);
  const b=brute(E,w);
  if((b===base)!==zero)throw Error("zero");
  if(forest){if(treeDP(G,w)!==b)throw Error("treeDP");forestChecks++;}
 }
 graphs++;
}
console.log({graphs,forestChecks});
```
