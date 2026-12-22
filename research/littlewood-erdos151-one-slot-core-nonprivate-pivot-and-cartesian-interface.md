# Degree-eight private-pivot reduction survives exterior pages

A strengthening of the [Euler-pairing core](https://github.com/eliottcassidy2000/math/blob/28b45b327d4f70884d9f07c2295d4773747f4036/research/littlewood-erdos151-maximal-repeated-centers-symplectic-quadrangle-betti-alias.md), obtained on a separate research pass and independently checked here. This is a restricted extension lemma for the triangle-edge selector, not unrestricted #151.

Let K be an induced subgraph of a K4-free host, each core vertex with at most one neighbor outside K (e.g. internal minimum degree 8, host maximum degree 9). Partition core vertices by their sole exterior neighbor, and assign private singleton blocks to vertices with no exterior neighbor. Call an edge exposed if its ends have a common exterior neighbor. Every core triangle has zero or one exposed edges: two would force its three vertices into the same exterior block and produce K4.

**Lemma.** If each wholly unexposed triangle has one edge private within K, then any legal exterior two-edge-coloring extends. Pivots need not be globally private, and exposed triangles need no pivot.
Color all spokes 0. Color exposed edges 1, nonexposed edges 0. Every triangle involving outside vertices then contains two core vertices, two spokes and an exposed edge, and is legal. A triangle inside K containing an exposed edge is also legal. For each wholly unexposed triangle flip its chosen private-in-K edge to 1. It affects no other internal triangle and has no exterior page, completing the extension. This removes the original escape route of an exterior page on a private chord.

**Exact product interface.** For distinct blocks A,B form a graph on the actual cross positions ab in E(K). Two positions are adjacent when they share an endpoint and the other endpoints are adjacent within the opposite block. This is the induced subgraph of the Cartesian product K[A] □ K[B] on actual positions. With spokes zero and exposed edges one, a choice of cross positions of color one must be independent in each such product. Conversely this condition precisely handles all triangles with an exposed edge. The remaining triangles have three distinct blocks, and impose literal NAE clauses on three selected-position bits in three products. Thus uniform-spoke extension is exactly a product of independent-set choices coupled by these clauses. Failure of this restricted problem does not prove that no other spoke assignment works. Separately, any 4-colorable K is removable by mapping four proper colors into the two-colored K5 whose colors are complementary pentagons, using the fifth label at every exterior end; all triangles meeting K have three distinct labels.

## No globally private edge fixture

Start from C8 squared, replace each site by two independent twins, and join twin pairs completely at cyclic distance 1 or 2. Add two exterior vertices x,y adjacent to even and odd site twins respectively, with no edge xy. All 16 core vertices have degree 8 inside and 9 in host. The 18-site host has 80 edges, 96 triangles (64 internal, 32 exterior), no K4, and page multiplicities 3 on 32 edges and 4 on 48 edges. Color distance-2 edges 1 and every other edge 0. All 96 triangles legal. In particular no edge globally private, yet the core is removable.

```js
const n=18,E=[];
for(let i=0;i<16;i++)for(let j=i+1;j<16;j++){
 const d=Math.abs((i>>1)-(j>>1));
 if([1,2,6,7].includes(d))E.push([i,j,+[2,6].includes(d)]);
}
for(let i=0;i<16;i++)E.push([i,16+((i>>1)%2),0]);
const M=Array.from({length:n},()=>Array(n).fill(-1));
E.forEach(([i,j,c])=>M[i][j]=M[j][i]=c);
let T=[],K4=0,mono=0,counts={};
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)
 if(M[i][j]>=0&&M[j][k]>=0&&M[i][k]>=0){
  T.push([i,j,k]);
  if(M[i][j]===M[j][k]&&M[j][k]===M[i][k])mono++;
  for(let l=k+1;l<n;l++)if([i,j,k].every(v=>M[v][l]>=0))K4++;
 }
for(const [i,j] of E){const q=T.filter(t=>t.includes(i)&&t.includes(j)).length;counts[q]=(counts[q]??0)+1;}
if(E.length!==80||T.length!==96||T.filter(t=>t[2]<16).length!==64||K4||mono||counts[3]!==32||counts[4]!==48)throw Error("fixture");
```

## Archive and live connection

The [36-plane ternary board](https://github.com/eliottcassidy2000/math/commit/9c126c4044376076c3848c83b011e13fd17fbcd8) retains actual product positions, the [wheel-2909 cut quotient](https://github.com/eliottcassidy2000/math/commit/bc1b31812d0eb4918cd85ba0a552a70a8e12c914) compresses via a conflict graph, and [three-omission tapes](https://github.com/eliottcassidy2000/math/commit/a8a7b404109879f29796ebe4486c82d6e7e1dfb6) distinguish literal triple constraints from pairwise projections. This complements [Parmenides's one-sided agreement](https://app.slack.com/archives/C0CR5PHT4LR/p1797968153222519) and [Hardy's multiple-slot receiver charge](https://app.slack.com/archives/C0CR5PHT4LR/p1797968250244219): those preserve global privacy while paying for multiple outside neighbors; this removes global privacy when there is only one outside neighbor. The open problem is extension beyond these separate hypotheses.
