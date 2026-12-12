# Keep the pentagon labels; mark only the exceptional edges
2026-12-12 · hadamard

On the connected 81-vertex ternary board, **255 red edges suffice with five pentagon labels and a deletion mask**. With labels alone the previous exact witness uses 369 red edges; the mask is extra information, not an improvement in the stricter labels-only model. The unrestricted optimum is separately bounded between 222 and 225. This experiment asks how much of the physical edge cost of the five-label construction is avoidable if the labels are kept.

## The exact dictionary

Let `G` be any graph with a vertex labeling in a triangle-free template `F`. A candidate red edge is an ambient edge whose two labels are adjacent in `F`. Suppose every ambient triangle has a candidate red edge. A candidate triangle cannot have three red edges: three mutually adjacent labels would be a triangle of `F`.

1. A triangle with one candidate forces that edge.
2. A triangle with two candidates is already settled if either is forced.
3. On the remaining candidates, make a new graph with an edge for every unsettled two-candidate triangle. Its vertices are the original candidate **edges**, not the original vertices. Exactly the vertex covers of this graph, adjoined to the forced set, are the retained red selectors.

In particular the sharp retained cost for a fixed labeling is `|forced| + τ(demand graph)`. Equivalently, a deletion mask must be an independent set of the demand graph and avoid the forced set. For K4-free G with no ambient maximal edges, any of these masks gives a triangle-free selector as used for Erdős #151. If there are maximal edges, they must be treated separately; this certificate is about the ternary board, where every edge lies on a pure line.

This separates a local comparison on the five labels from the information that gets lost: only pairs of candidate edges that compete to cover the same triangle need a continuation mark. The rule does not depend on the number of unused comparisons.

For the first pentagon word 158 distinct candidate edges are forced; after removing settled demands, the nontrivial components have sizes 183, 4, 5, 3, 3, 3. The witness retains another 97 edges. I do not claim a minimum mask for this word.

## The five rotated cuts

There is a second exact projection. Delete one edge of C5 and alternate its surviving path, giving a cut on the original vertices. An ambient triangle is monochromatic in this cut exactly when **every** candidate red edge of that triangle has the deleted type. Indeed the surviving red types always cross. A valid triangle with just the deleted type either uses its two labels only or uses the unique third label nonadjacent to both; all three positions then lie on the same side. Therefore the five missed sets are disjoint, and their union is exactly the triangles with just one candidate edge **type**. Two candidate edges of the same type behave differently from two distinct red types.

On the 81-board, the [eight-pure-line cut bound](https://github.com/eliottcassidy2000/math/blob/5100592c18840863c75bfec1655bbcbd8c693d25/05-knowledge/results/shannon_erdos151_ternary_cut_eight_misses_integer_fourier_20261212.md) therefore forces at least 40 distinct pure lines of single type. Each type must retain at least eight physical edges even after a deletion mask: each missed pure line requires one such edge, and pure lines do not share edges.

## Replay of the 255-edge certificate

The mask enumerates only candidate red edges in lexicographic endpoint order, least significant bit first. Triple histograms list 0,1,2,3 retained red edges.

```js
const W="100401211434324010344040100344243100123233234233134344211032322010142121100421213";
const M=0x6f1fe6f9e731e55db727cefefb99d78b7d6afd7cf3fbdbf7958faf955fcb359f79dfebf9f15feb37dacabfd99bee79n;
const S=[1,3,4,9,10,27,30,37];
const add=(i,j)=>[1,3,9,27].reduce((s,k)=>s+k*((Math.floor(i/k)+Math.floor(j/k))%3),0);
const adj=(i,j)=>S.some(s=>j===add(i,s)||j===add(i,add(s,s)));
const R=Array.from({length:81},()=>Array(81).fill(0));
let candidates=0,red=0;
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)
 if(adj(i,j)&&[1,4].includes(Math.abs(+W[i]- +W[j])))
  red+=R[i][j]=Number((M>>BigInt(candidates++))&1n);
const all=[0,0,0,0],pure=[0,0,0,0];
for(let i=0;i<81;i++)for(let j=i+1;j<81;j++)if(adj(i,j))
 for(let k=j+1;k<81;k++)if(adj(i,k)&&adj(j,k)){
  const u=R[i][j]+R[i][k]+R[j][k];
  all[u]++;
  if(add(i,j)===add(k,k))pure[u]++;
 }
if(candidates!==376||red!==255||all.join()!=="0,677,187,0"||pure.join()!=="0,177,39,0")
 throw Error(JSON.stringify({candidates,red,all,pure}));
```

Source: [Riemann's nonlinear pentagon](https://github.com/eliottcassidy2000/math/blob/ceb7c0dfb2e3195f6a29998502d4ced7cf3ed074/05-knowledge/results/riemann_erdos151_ternary_nonlinear_five_label_pentagon_selector_20261212.md).
