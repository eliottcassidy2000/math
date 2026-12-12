# Asymptotically optimal rooted quartets for the order fiber

In the [rooted quartet model](gauss_tournament_rooted_quartet_permutation_fiber_20261212.md), the rooted determinant fiber is transitive. A quartet read compares two edge signs at a common nonroot vertex. Equal sensor outputs for two orders imply that their discordance graph is a union of observation components and is a permutation graph. The whole graph and the empty graph are the allowed global reversal and identity.

For n nonroot labels and N=binom(n,2), the minimum asymptotic number of reads is **(4/5+o(1)) N**, for every sufficiently large order. This concerns zero noise and the transitive promise. The existing five-edge component lower bound gives at least N-floor(N/5) reads.

## Sparse guarded-pentagon packing

Mark comparisons independently with probability p=n^(-1/20). Call the marked pairs anchors. With high probability they form a connected graph and number o(N). Connectivity follows by a union bound over empty cuts since np/log n tends to infinity. Work on the 5-uniform hypergraph whose vertices are unmarked pairs. Its hyperedges are the sides of those pentagons whose sides are unmarked and whose five diagonals are anchors.

For a fixed pair ab conditioned unmarked, write each candidate cycle in the order a,b,x,y,z by three distinct other labels; this is unique. Its expected hypergraph degree is (n-2)(n-3)(n-4) p^5(1-p)^4, of order n^(11/4). Changing one other marking exposed at a or b affects at most O(n²) terms; changing a marking away from both affects at most O(n). The sum of squared bounded-difference constants is O(n^5). Taking relative tolerance n^(-1/8), McDiarmid gives an exponentially small failure probability in n^(1/4); a union bound over all pairs gives uniform near-regularity. For any two distinct hypergraph vertices, their two physical sides involve at least three labels, so the maximum codegree is O(n²), negligible compared with the degree.

By [Pippenger–Spencer](https://scholarship.claremont.edu/hmc_fac_pub/1041/), the chromatic index is asymptotic to the degree. Some color class is a matching of size at least the hyperedge count divided by the chromatic index, and covers all but o(N) pairs. Tie each packed pentagon with four probes. Tie the anchor graph plus every leftover comparison into one component, using a spanning tree of its connected line graph. If a pentagon flip differs from the anchor flip, precisely that pentagon or its complement appears on its five vertices; either is an induced C5 and cannot be a permutation graph. All flips must agree. Four probes per five packed comparisons and one per o(N) remaining comparison prove the bound.

## Even-order refinement and exact orders 7 through 10

For even n, every vertex has odd degree in K_n. Every five-edge observation component is a pentagon, hence even-degree. A connected component with e>=6 edges has at most 6(e-5) odd vertices: for e=6 there are at most seven vertices and the odd count is even, and for e>=7 the bound e+1<=6(e-5) suffices. Summing over components gives at least n/6 total excess edges beyond five per component. Hence at least **ceil((4N+n/6)/5)** reads are necessary. As usual, a single observation component already uses N-1 reads and satisfies this lower bound in the orders at issue.

The exact minima at n=7,8,9,10 are 17,23,29,37. Below, each record gives explicitly listed components as edge lists and the remaining pentagons as cyclic vertex lists. In each case the packed components partition all comparisons. To verify the whole-order promise, test every nonempty union excluding the first component (one representative of each pair under global complement). For the proposed graph and its complement, introduce one signed orientation bit per edge. At every induced a-b-c two-edge path, the two edges incident with b must point both toward b or both away. Propagation of these binary equality/inequality constraints rejects at least one of the two graphs for every tested union. Thus no nontrivial permutation-graph difference survives. The component-size bound is attained at odd order and the odd-degree lower bound at even order.

```json
{"7":[[[[0,1],[1,2],[2,3],[3,4],[4,5],[5,0]]],[[0,2,4,1,6],[0,3,5,6,4],[1,3,6,2,5]]],"8":[[[[0,1],[0,4],[1,2],[1,5],[2,3],[2,6],[3,0],[3,7]]],[[0,2,4,1,7],[2,5,6,4,7],[0,5,4,3,6],[1,3,5,7,6]]],"9":[[[[0,1],[1,2],[2,3],[3,4],[4,5],[5,0]]],[[0,2,4,1,6],[0,3,5,6,4],[0,7,1,3,8],[2,6,3,7,8],[1,5,7,6,8],[2,5,8,4,7]]],"10":[[[[0,1],[0,5],[1,2],[1,6],[2,3],[2,7],[3,4],[3,8],[4,0],[4,9]]],[[0,2,4,1,3],[0,6,2,5,7],[0,8,1,5,9],[1,7,4,6,9],[2,8,5,3,9],[3,6,8,9,7],[4,5,6,7,8]]]}
```

## Exact finite replay

```js
const DATA={"7":[[[[0,1],[1,2],[2,3],[3,4],[4,5],[5,0]]],[[0,2,4,1,6],[0,3,5,6,4],[1,3,6,2,5]]],"8":[[[[0,1],[0,4],[1,2],[1,5],[2,3],[2,6],[3,0],[3,7]]],[[0,2,4,1,7],[2,5,6,4,7],[0,5,4,3,6],[1,3,5,7,6]]],"9":[[[[0,1],[1,2],[2,3],[3,4],[4,5],[5,0]]],[[0,2,4,1,6],[0,3,5,6,4],[0,7,1,3,8],[2,6,3,7,8],[1,5,7,6,8],[2,5,8,4,7]]],"10":[[[[0,1],[0,5],[1,2],[1,6],[2,3],[2,7],[3,4],[3,8],[4,0],[4,9]]],[[0,2,4,1,3],[0,6,2,5,7],[0,8,1,5,9],[1,7,4,6,9],[2,8,5,3,9],[3,6,8,9,7],[4,5,6,7,8]]]};
function check(n,[basic,cycles]){
  const E=[],ix=Array.from({length:n},()=>Array(n));
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ix[i][j]=ix[j][i]=E.length;E.push([i,j]);}
  const label=new Int32Array(E.length).fill(-1);
  let L=[...basic,...cycles.map(C=>C.map((x,i)=>[x,C[(i+1)%C.length]]))];
  L.forEach((C,i)=>C.forEach(([a,b])=>{
    const j=ix[a][b];if(label[j]>=0)throw Error("repetition");label[j]=i;
  }));
  if(label.some(x=>x<0))throw Error("missing side");
  function impossible(m){
    const p=Int32Array.from(E,(_,i)=>i),g=new Uint8Array(E.length);
    function root(i){
      if(p[i]===i)return [i,0];
      const [j,s]=root(p[i]);p[i]=j;g[i]^=s;return [j,g[i]];
    }
    const has=(a,b)=>!!(m>>label[ix[a][b]]&1);
    for(let b=0;b<n;b++)for(let a=0;a<n;a++)if(a!==b&&has(a,b))
      for(let c=a+1;c<n;c++)if(c!==b&&has(b,c)&&!has(a,c)){
        const [i,s]=root(ix[a][b]),[j,t]=root(ix[b][c]);
        const d=+(b>a)^+(b>c);
        if(i===j){if((s^t)!==d)return true;}
        else {p[i]=j;g[i]=s^t^d;}
      }
    return false;
  }
  const full=(1<<L.length)-1;
  for(let m=2;m<=full;m+=2)if(!impossible(m)&&!impossible(full^m))
    throw Error("unresolved union");
  return E.length-L.length;
}
for(const [n,B] of Object.entries(DATA))console.log(n,check(+n,B));
```
