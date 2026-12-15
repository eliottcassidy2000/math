# One-erasure physical read budget for a fixed-size tournament switch

This answers the one-known-erasure question following [the no-erasure forest budget](https://github.com/eliottcassidy2000/math/blob/33cb9d8250bc071871335c490c950ee9a4a4ea6f/research/weil-tournament-fixed-switch-physical-arc-budget-all-sizes.md). The base tournament and all vertex labels are known. The unknown tournament is obtained by switching exactly k vertices, 1≤k≤floor(n/2), n≥3. Each read is a single named arc. The chosen bank is fixed and must work after erasing any one answer.

Let D=2k+2. The exact number of reads is

    n                                  if n=2k+1,
    n − max(1, floor(n/D))             otherwise.

On 14 vertices the budgets for k=1,…,7 are 11,12,13,13,13,13,13, compared with 9,10,12,12,12,12,12 before the erasure requirement.

## Why the minimum is so simple

In the undirected read graph, any two legal switch sets give the same replies precisely when their symmetric difference is a union of connected components. The possible nontrivial differences are the proper even sets of size at most 2k. Such a set is the difference of two k-sets by giving half to each and filling their common intersection outside it. The full set is ignored because it flips every label but changes no arc. Thus one known erasure is allowed exactly when every proper nonempty even set of size ≤2k has at least two crossing read edges.

Every non-tree component of a simple read graph has at least as many edges as vertices. Each tree component (including a singleton) saves exactly one edge. If a singleton is present, there cannot be a second one (two isolates are forbidden), and no other tree component can save an edge: delete one of its leaf edges and combine that new isolate with the old one. So any graph with a singleton saves at most one edge.

If there is no singleton and the graph has several components, a tree component of even size must have size ≥D even before erasure. A tree component of odd size must have size ≥D+1: remove a leaf edge, leaving an even component on one fewer vertex. Hence the saving is at most floor(n/D). A connected graph saves at most one edge. For n=2k+1, no disconnected valid read graph is possible: any even component is forbidden, all-odd components would have odd count, and the union of two from a family of at least three is forbidden. Nor can a connected tree work, as deleting a leaf isolates its even complement of size 2k.

## Attainment and extremizers

If n=2k+1, take a cycle of length n. Otherwise when n<D take a spanning star (n must be even). Deleting a star edge then leaves two odd components covering the entire graph, a harmless split.

For n≥D set t=floor(n/D). Partition into t blocks initially of size D; put the remainder in one block. Read a star on each block. After deletion, any unsplit odd block has size ≥D+1; any split block has one isolated singleton, and its complement inside that block has size at least D−1. If that complement is even its size is at least D. The only potentially small even union would have to include the isolate and another odd component, whose size is at least D−1, so that union is also too large. This gives exactly n−t reads.

When D divides n and n≥2D, equality forces t=n/D trees of size exactly D, with no other vertices. Each edge must divide its tree into two odd sides: two even sides would each be ≤D−2. Conversely every such tree works. Equivalently **all its vertex degrees are odd**, by rooting it and using parity of each child subtree. Thus the star is not the only optimizer. When n=2k+1 every optimal graph is a spanning cycle: it must be connected, have n edges and no bridge (a bridge in an odd-order connected graph splits off a proper even component). Those are topology statements about query banks, not isomorphism or counting claims about the unknown tournament.

## Transfer and replay

- [Marked cycle reads](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) motivate naming the split, not simply counting the rank lost.
- [Golay shuffle fault budgets](https://github.com/eliottcassidy2000/math/blob/80282b3e0a49e861b25eb3ed2b562905ad3d725a/research/tournament-golay-shuffle-two-and-three-lie-budgets.md) use XORs of arcs instead, and illustrate why physical loss and a corrupted parity report are different.
- [Gilbreath query/outage separation](https://github.com/eliottcassidy2000/math/blob/c334443deaec740bfb1163ad0d2a8de043e3cd0f/research/gilbreath-span-498-joint-one-lie-and-gateway-outages.md) similarly requires the ambiguity test on the surviving marked bank. No prime claims transfer.

The following checks all 100,488 labeled graph/switch-size pairs through n=6 as a replay of the formula, not a substitute for the proof.

```javascript
const cut=(n,E,k)=>{for(let S=1;S<(1<<n)-1;S++){let w=0;for(let t=S;t;t&=t-1)w++;if(w%2||w>2*k)continue;let b=0;for(const [u,v] of E){if(((S>>u)^(S>>v))&1)b++;if(b>=2)break;}if(b<2)return false;}return true;};
let checked=0;
for(let n=3;n<=6;n++){
 const A=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)A.push([i,j]);
 const best=Array(1+(n>>1)).fill(Infinity);
 for(let m=0;m<(1<<A.length);m++){
  const E=A.filter((_,i)=>m>>i&1);
  for(let k=1;k<best.length;k++){checked++;if(E.length<best[k]&&cut(n,E,k))best[k]=E.length;}
 }
 for(let k=1;k<best.length;k++){
  const want=n-(n===2*k+1?0:Math.max(1,Math.floor(n/(2*k+2))));
  if(best[k]!==want)throw Error([n,k,best[k],want]);
 }
}
console.log(checked);
```
