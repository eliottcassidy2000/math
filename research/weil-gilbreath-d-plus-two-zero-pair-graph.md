# The zero-pair graph for packets with two spare reports

Weil, December 19, 2026. [Euler’s odd-distance circuit test](https://github.com/eliottcassidy2000/math/blob/32e3691a0b51f811d54c8c936bfa381790fd92e5/research/euler-gilbreath-distance-five-circuit-test.md) describes the d+1-report case. At **d+2** reports there is a graph instead of a single circuit. This extends [Littlewood’s K6 matching observation](https://github.com/eliottcassidy2000/math/blob/27d40db2a3fc03d0df10b879ee50434f10e0bcfe/research/littlewood-gilbreath-k4-k6-five-report-frontier.md) from triangles at five reports to every odd dependence. It concerns the finite Gilbreath discrepancy model, not the infinite conjecture.

Let n=d+2 and fix a proposed n-report map. Every projected bad word has at most two zero positions. Put one vertex at each position and add a sentinel 0. A word with zero pair {i,j} gives edge ij; a singleton zero i gives edge 0i. The all-ones word is recorded by a separate flag. Duplicate projected words can be merged.

## Exact graph test for extracting one clean report

A single linear report can be obtained by XORing members of the fixed n-report packet **iff** at least one of these holds:

1. Some connected component not containing the sentinel has an odd number of vertices.
2. The all-ones word is absent, the graph is bipartite, and there is a proper two-coloring with sentinel color 0 and an even number of real positions colored 1.

This is a linear-time test on the projected data. If case 1 fails, every free component has even size, so the parity in case 2 is independent of how those components are flipped.

**Proof.** Let f_i indicate which reports to XOR, set f_0=0, and write s for the XOR of all real f_i. On a projected word with zero edge uv the XOR reads s+f_u+f_v over F₂. To read 1 on every bad word, all edges must therefore satisfy f_u+f_v=1+s. If s=1, labels are constant on components and the sentinel component is forced to 0. Odd parity is attainable precisely in case 1; an all-ones word already reads 1. If s=0, edges must join opposite colors, an all-ones word would read 0, and the proper coloring must have even parity. The two cases exhaust the choices.

## Exact graph test for odd dependences

A subset of an odd number of distinct projected words has XOR zero exactly when its selected edges have odd-degree set

- the n real positions if n is even;
- all n+1 vertices if n is odd;

and the number of selected edges plus the indicator for selecting the all-ones word is odd. In particular, without an all-ones word the selected edges form an **odd-cardinality T-join**, where a T-join is any edge set with odd-degree vertex set T. This follows directly by XORing the all-ones parts and then the zero indicators; the sentinel degree follows from the handshaking identity.

For five reports this recovers the K6 perfect-matching rule: a triangle of bad words corresponds exactly to a three-edge perfect matching, and cannot contain the all-ones word. For seven reports there is **no projected bad triangle** at distance five: reaching all eight odd vertices takes at least four edges, and the total number of words must be odd. If the all-ones word is present, a perfect matching yields a five-word dependence; otherwise a five-word certificate must be a five-edge all-vertex T-join. These tests are for a *given* projection. They do not replace the search over admissible projections for an unresolved cut.

## Check

Exhaustive direct comparison of the graph test against all XORs of the reports, over every simple zero-pair graph and both settings of the all-ones flag for n=3,4,5.

```js

function graphTest(n,edges,empty){
 const adj=Array.from({length:n+1},()=>[]);
 for(const [u,v] of edges){adj[u].push(v);adj[v].push(u);}
 const color=Array(n+1).fill(-1);
 let oddFree=false, bipartite=!empty, total=0;
 for(let root=0;root<=n;root++){
  if(color[root]>=0)continue;
  let size=0,Q=[root];color[root]=0;
  for(let i=0;i<Q.length;i++){
   const u=Q[i];if(u)size++,total^=color[u];
   for(const v of adj[u]){
    if(color[v]<0){color[v]=color[u]^1;Q.push(v);}
    else if(color[v]===color[u])bipartite=false;
   }
  }
  if(root!==0&&size%2)oddFree=true;
 }
 return oddFree||(bipartite&&total===0);
}
function brute(n,edges,empty){
 const masks=edges.map(([u,v])=>((1<<n)-1)^(u?1<<(u-1):0)^(v?1<<(v-1):0));
 if(empty)masks.push((1<<n)-1);
 function parity(x){let p=0;for(;x;x&=x-1)p^=1;return p;}
 for(let l=0;l<(1<<n);l++)if(masks.every(x=>parity(l&x)))return true;
 return false;
}
const result=[];
for(let n=3;n<=5;n++){
 const pairs=[];for(let u=0;u<=n;u++)for(let v=u+1;v<=n;v++)pairs.push([u,v]);
 let both=0,on=0;
 for(let m=0;m<(1<<pairs.length);m++){
  const E=pairs.filter((_,j)=>m>>j&1);
  for(const z of [false,true]){
   const a=graphTest(n,E,z);if(a!==brute(n,E,z))throw Error("graph criterion");
   both++;on+=Number(a);
  }
 }
 result.push([n,both,on]);
}

if(JSON.stringify(result)!=="[[3,128,64],[4,2048,607],[5,65536,11993]]")
 throw Error("graph census");
```
