# The two-spoke law mismatch occurs in Darby's actual graph

2026-12-12. [Cauchy's abstract two-edge receipt](https://github.com/eliottcassidy2000/math/commit/d2f820918547e3e84bf83b51a2208634274fec36) has an actual finite realization. Two induced four-label shift cones in a single Darby forward link share exactly their apex and two spokes. There are no extra edges between the private parts and hence no cross-piece triangles. The two copies assign different canonical joint retention laws to their common spokes, with the same 13/86 total variation gap as in the abstract model.

## Embedding: use seven physical labels and two different charts

Embed the seven-label shift graph in the forward link of a single actual A, via [the legal countdown construction](https://github.com/eliottcassidy2000/math/commit/bed1d9c57103dde301a156f19f31629680329714) (also [Littlewood's lift](https://github.com/eliottcassidy2000/math/commit/367ea0928ccd5a6ffec7c9fa9d3894c33741f28f)). Denote its pair vertices by ij. On the first piece use 12,13,14,23,24,34 in their standard roles. On the second use the following local chart on the **same** host:
```
local role    12  13  14  23  24  34
physical      25  67  13  12  57  26
```
The four-label undirected shift base is a path on five vertices plus one isolated vertex. In the first piece its path is 24–12–23–34–13; in the second the physical path is 57–25–12–26–67. The isolated base vertices are respectively 14 and 13. The pieces share exactly A,12,13, with the wedge of spokes A–12 and A–13 and no edge between their leaves. Neither private set {14,23,24,34} and {25,67,57,26} has an edge to the other: check that no end in either private set is a start in the other. Using an induced lift keeps this property on the actual ordinal host and rules out extra cross-piece triangles in the union.

The second chart is an isomorphism of the **undirected** shift bases. It does not preserve the ambient direction on every shift edge. This is enough to apply the canonical retention law (a probability law on undirected edge subsets); it is not a claim about an overlap of two arbitrarily large charts with the ordinal edge directions pinned.

## Why the locks cannot both be satisfied

In the first piece the two common leaves are local roles (1,2),(1,3), a same-first-label fan. In the second their local roles are (2,3),(1,4), disjoint label pairs. By Cauchy's computation for the canonical mixture (three equiprobable ordered tags with weight 27/43, or four with weight 16/43), the probability both common spokes are kept is 1/2 in the fan and 73/172 in the disjoint case. Both single-edge probabilities are 28/43. Therefore the common two-edge marginal has total variation gap 13/86. No common probability space can realize both named canonical laws even though the only shared constraints are two physical edges. By the triangle inequality any actual coupled law deviates from at least one named canonical local law in total variation by at least 13/172.

This is a counterexample to simultaneous prescribed canonical marginals on all finite chart embeddings. It does **not** prove that a full Darby selector attaining 28/43 has to induce canonical laws on these particular finite charts. Finite cones can beat 28/43, and the known rigidity acts after an infinite/cofinal thinning that may move the marked edges. The next necessary gate is either to propagate the wedge through arbitrarily large overlapping charts and prove marked rigidity, or to turn the finite actual overlap into a weighted capacity certificate without requiring canonical marginals.

## Exact structural replay

```js
const first=["12","13","14","23","24","34"];
const second=["25","67","13","12","57","26"];
const adj=(x,y)=>x[1]===y[0]||y[1]===x[0], shared=new Set(["12","13"]);
let checked=0;
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++){
  if(adj(first[i],first[j])!==adj(second[i],second[j]))throw Error("chart");
  checked++;
}
for(const x of first)for(const y of second)if(!shared.has(x)&&!shared.has(y)){
  if(x===y||adj(x,y))throw Error("cross");
  checked++;
}
if(second.indexOf("12")!==3||second.indexOf("13")!==2||adj("12","13")||checked!==31)
  throw Error("wedge");
```
The replay verifies the overlap, not legality of ordinal labels; that comes from the existing induced seven-label lift.
