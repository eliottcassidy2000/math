# Every minimum-size deletion mask removes the even-square path-layer defect

The named path-layer result [previously showed](https://github.com/eliottcassidy2000/math/commit/14ff195fb02db0175f487052fa7d5e6ff28b75ed) that on an even n×n square one can delete a matching of n/2 comparisons and fit the remainder into n/2 layers. In fact **any** n/2 distinct deletions work, including a single-row star, mixed stars, and masks with cycles.

Let n=2k, and represent the comparison mask as a spanning subgraph of K_(2k,2k). A layer is a linear forest. For *every* deletion mask D:

- If |D|<k, the least number of layers is k+1.
- If |D|=k, there is a partition into k Hamilton paths. Their endpoints can be prescribed pair by pair to be the endpoints of the corresponding edges in D.
- If k≤|D|<2k, the least number of layers is k.
- If |D|≥k with no upper restriction, k layers always suffice (and may no longer be necessary).

The proof uses a useful older primary source: Hilton and Rodger's [Hamiltonian decompositions of complete regular s-partite graphs](https://doi.org/10.1016/0012-365X(86)90186-X), Discrete Math. 58 (1986), 63–78, especially Corollary 10 (p. 77; [scan](https://www.academia.edu/24016138/Hamiltonian_decompositions_of_complete_regular_s_partite_graphs)). It is an exact bipartite rainbow-extension statement in the range needed here.

## Distinguished holes are rainbow

Take |D|=k. Give each marked edge its own color and ask for a Hamilton decomposition of the full K_(2k,2k) extending those colors. Once found, deleting the marked edge in each cycle gives exactly the required Hamilton paths.

Let a≥b be the numbers of occupied vertices on the two sides of D, after transposing if necessary. Each is at most k. If D is not a matching then b<k. Regard the marked colors as a partial path-coloring of the complete a×b subrectangle: each currently colored class is a single edge. Hilton–Rodger Corollary 10 extends every such partial path-coloring with k colors to a Hamilton decomposition of K_(2k,2k), precisely when in this parameter range a≤k and b<k. Thus no assumption about the shape of the deletion graph is needed. The mechanism behind the corollary is first to fill the small rectangle without making a monochromatic cycle: the narrower side gives one endpoint of each uncolored edge fewer than k forbidden colors. Then Theorem 7 performs connected detachment of the completed coloring. For this small rectangle every color has a strict deficit that leaves room to connect its paths outside the rectangle.

For the remaining matching case, put both partite sets on Z/(2k). Each color i (0≤i<k) consists of edges of differences 2i and 2i+1, forming a Hamilton cycle: alternating between the matchings changes the row label by 1 or −1. A transversal matching of these cycles is explicit. Use row 2i for the i-th edge and column (4i+ε_i) mod 2k, where ε_i∈{0,1} distinguishes repeated even residues 4i mod 2k. Any even residue occurs at most twice, since i↦2i mod k has fibers of size at most two. The edge has difference 2i+ε_i and hence color i. Relabeling realizes any matching D of size k (and the cycles can be named afterward to respect given colors).

## Sharpness and monotonicity

A forest on 4k vertices has at most 4k−1 edges, so k layers can carry only 4k²−k edges. This rules out |D|<k. To see k+1 suffice even before deletion, take the matching transversal construction, use the k surviving Hamilton paths, and give the omitted matching its own layer. For |D|≥k, choose any k-edge subset of D and then prune the remaining edges from its k paths. For |D|<2k some row has no deletion and still has degree 2k, while each layer has maximum degree 2; thus at least k layers are still necessary.

The argument concerns named path-packing reads, as in the [layer-to-linear-forest dictionary](https://github.com/eliottcassidy2000/math/commit/82ed7e8ae5740fd34278112a440cf15153430bff). It is not a statement about supports or degree of the unmarked Hamilton total. The useful distinction is that endpoint matching *in the deletion graph* is unnecessary: high deletion degree at a vertex is simply a prescription for that same vertex to be a path endpoint in several different factors.

## Replay: matching case and exact color cycles

```js
for(let k=1;k<=128;k++) {
  const n=2*k, used=new Set();
  for(let i=0;i<k;i++) {
    const a=2*i,b0=(4*i)%n,b=used.has(b0)?b0+1:b0;
    if(used.has(b)||Math.floor(((b-a+n)%n)/2)!==i)throw Error("not rainbow");
    used.add(b);
    let row=a;
    const seen=new Set();
    for(let j=0;j<n;j++) {
      seen.add(row);
      const column=(row+2*i)%n;
      row=(column-(2*i+1)+n)%n;
    }
    if(seen.size!==n||row!==a)throw Error("not Hamiltonian");
  }
}
```
