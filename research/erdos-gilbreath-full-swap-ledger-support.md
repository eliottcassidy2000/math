# All possible six-swap ledgers of the full fence chart

There are **74,598** possible labeled ledgers (six named swap counts) in the full 24-fence chart. This is support, not the distribution in the [six-pair polynomial](https://github.com/eliottcassidy2000/math/blob/42c67d0d78518dc1a54ba8eaaee59335d64fd945/research/erdos-gilbreath-full-fence-six-pair-tree-law.md). It does not require any split or the [no-rainbow condition for independent categorical laws](https://github.com/eliottcassidy2000/math/blob/e5f3726567df3f34ad46ea4ff30ca6bf450e3d05/research/weil-permutation-fence-rainbow-triangle-exact-factorization-gate.md).

Put the six coordinates on a tetrahedron. A nonnegative integer ledger of sum 23 occurs iff:

- each edge has at most **12** edits;
- each pair of opposite edges has at most **18** in total;
- each triangular face has at most **20** in total.

All 13 bounds are individually necessary. The support by number of nonzero coordinates (3,4,5,6) is **1,068 / 12,684 / 36,042 / 24,804**.

## Arbitrary sizes and colors

For any collection F of swap names on n labels, consider the graph of those swaps on the labels, and write b_1,...,b_j for its component sizes (including isolates). The swaps generate the product of symmetric groups on their components. Consequently the subgraph of the permutation chart using only these swaps has n!/prod(b_i!) connected components (cosets), and its graphic rank is r(F)=n!−n!/prod(b_i!).

If colors pool different swap names, a prescribed nonnegative count per color with total n!−1 is attainable iff for **every** subset of colors its total count does not exceed r(F) for their union of swap names. This is the graphic/partition instance of [Edmonds's matroid intersection theorem](https://doi.org/10.1016/S0167-5060(08)70817-3). Explicitly, apply it on the edges of the permutation graph with a partition-matroid cap x_c per color. For any subset A assigned to the graphic rank side of the intersection test, let D be the colors whose complement E\A has fewer than x_c edges. Adding those missing edges back to A gains at most their count in graphic rank. The rank of the union of those full colors is at least Σ_D x_c by hypothesis. Thus r_graph(A) + Σ_D |(E\A)_c| ≥ Σ_D x_c; the other colors contribute their full cap on the partition side. This verifies the intersection test, so a forest of size n!−1 realizes every cap exactly.

For all names separate, close each component of F to a clique. This preserves r(F) and only adds nonnegative ledger entries, so the tests reduce to the label set partitions. The argument is a nonlaminar extension of the [hierarchy's antichain rank test](https://github.com/eliottcassidy2000/math/blob/13fdef2c7ddb4efb9cd27435d99400d0ca2df14c/research/riemann-laminar-fence-all-counts-antichain-criterion.md). At n=4 the only nontrivial proper partition shapes are 2+1+1, 2+2 and 3+1, giving the listed inequalities.

## The two extreme signatures

The convex hull of the ledgers has **96 vertices**, supported on only three swap names apiece. Give the six coordinates distinct rewards and run descending-reward Kruskal on the full chart, in batches of one swap name. The count at each batch is the gain in graphic rank, regardless of which equal-reward edges Kruskal picked; the positive-gain names form a spanning tree on the four labels. Every vertex is exposed by some such distinct rewards (perturb an exposing objective inside its open strict cone). The first merge always contributes 12. If the second merge touches it, the next gain is 8 and the final gain 3, for signature (12,8,3), with 6×4×3=72 labeled vertices. If the second is opposite, the gain is 6 and the last is 5, for signature (12,6,5), with 6×1×4=24 vertices. This is the exact 3+1 versus 2+2 split at the level of extremal edit inventories.

## Exact census replay

Coordinates are 12, 13, 14, 23, 24, 34. The witness for each inequality violates that bound and passes every other one.

```js
const tri=[[0,1,3],[0,2,4],[1,2,5],[3,4,5]], opp=[[0,5],[1,4],[2,3]];
const caps=[...Array.from({length:6},(_,i)=>[[i],12]),...opp.map(e=>[e,18]),...tri.map(e=>[e,20])];
let N=0, types=Array(7).fill(0), W=Array(13).fill(null);
function walk(x,l){if(x.length<5){for(let j=0;j<=l;j++)walk([...x,j],l-j);return;}x=[...x,l];const over=caps.map(([e,c])=>e.reduce((a,i)=>a+x[i],0)>c).flatMap((v,i)=>v?[i]:[]);
if(over.length===1)W[over[0]]??=x;
if(over.length)return;N++;types[x.filter(Boolean).length]++;
}
walk([],23);if(N!==74598 || types.join()!=='0,0,0,1068,12684,36042,24804' || W.some(x=>!x))throw Error('census');
console.log({N,types,W});
```

These ledgers count composite-fence repair trees, not consecutive prime blocks.
