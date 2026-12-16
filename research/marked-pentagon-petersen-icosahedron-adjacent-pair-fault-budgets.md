# Mark the pentagon, not just the ambient graph

**Result in the physical edge-XOR model.** Compared with the [unrestricted Petersen pair promise](https://github.com/eliottcassidy2000/math/blob/c01fc0efe88f7e43e2468747819187ecce35abf1/research/petersen-cut-reads-fixed-twelve-g-adaptive-nine-g-plus-two.md), restrict the hidden pair to the endpoints of an edge on a specified pentagon. The input is null, or one such pair in one of G disjoint copies. Each physical edge gives one XOR report; corruptions occur after that measurement. No read is repeated. Distinct physical edges with the same truth table may be read separately. The target is just null vs nonnull.

| Ambient graph | Report errors | Fixed | Adaptive |
|---|---:|---:|---:|
| Pentagon alone | 1 | impossible | impossible |
| Petersen, marked pentagon | 1 | 8G | 5G+2 |
| Icosahedron graph, marked vertex link | 2 | 13G | 10 for G=1 |

The Petersen result is unchanged by up to two announced unavailable informative edges per copy, provided that when there are two, their two-element *support sets in the promise space* are disjoint. If they intersect, some nonnull input has distance two from null even in the entire remaining bank.

## The marked-pentagon dictionary

The archive's [paired-read model](https://github.com/eliottcassidy2000/abstract-structures/blob/06dffc135a199a30993a0d33faeebeaa27affddb/concepts/curvature-and-duality/moore-platonic-pair-read-exact-fault-budget.md) treats a single hidden vertex. To use it here, take the **five candidate marked pairs** (not the physical vertices) as vertices of a new graph. Put pair i at physical edge (i,i+1), with subscripts modulo five.

* Physical edge (i,i+1) reads one exactly on hidden pairs i−1 and i+1: its own pair cancels. These five reports form a pentagram in the new graph.
* Any physical edge from i to outside the pentagon reads one exactly on pairs i−1 and i. These reports form one parallel copy of the complementary cycle per outward edge per vertex. Edges with both endpoints outside are constant and can be ignored.
* The bare pentagon yields degree two in promise space, hence distance two and no one-error decoder. In Petersen there is one outward edge per vertex, yielding exactly K5; the pentagram and its complement are the two distinct five-cycles. In the icosahedron, the neighbors of one vertex induce a pentagon and each has three outward edges, yielding a simple pentagram and a tripled complementary cycle.

In the Petersen atlas, each candidate thus has four witnesses, crossing the one-error requirement of three. In the icosahedron it has eight witnesses, crossing the two-error requirement of five. This makes the three-to-five jump a change in required distance with **new independent edge reports**, not a claim that five sites or a Platonic picture alone can correct two errors.

## Petersen proof

For a fixed bank, opposite-class distance at least three is equivalent to minimum degree three on the five promise vertices. At least eight reports are required by total incidence, and K5 minus a two-edge matching supplies eight. That same argument works after announced deletions: if they form a matching of size at most two, complete it to a two-edge matching and use the complement. Deletions that intersect leave degree two and make disambiguation impossible.

For feedback, use a five-cycle per patch avoiding any announced deletions. Such a cycle exists even after removing the disjoint pair 01 and 23: use 0,2,1,3,4,0. Read the union of these cycles. No ones excludes every mark; two or more exclude null. After one yes, only the two promise vertices on its edge can have survived, both with their error spent, as has null. One unused incident edge per surviving vertex suffices to distinguish them from null, so at most 5G+2 reads are used.

For the lower bound, on the all-zero transcript stop the clock at the first query r by which every promise vertex has at least two hits. Correctness requires reaching this point and r≥5G. Flip the answer at r to one. Null and at least one newly covered vertex have each used their error, so at least one more query is needed. If r=5G, incidence equality gives exactly two hits per vertex; then both endpoints of the final query are newly covered. Their only shared query was just read. Answer zero to the first spare query: at least one endpoint survives alongside null, so a second spare is necessary. If r>5G, even one spare gives at least 5G+2. All arguments remain valid after disjoint announced deletions.

## Icosahedron proof and replay

Fixed distance five requires at least ceil(25/2)=13 reports per copy. Keep the three parallel cycles (degree six) and remove two nonincident edges: there are thirteen reports and minimum degree five. For one patch, feedback requires exactly ten reads. The following complete minimax replay keeps the mismatch counts of the six hypotheses and the physical set still unread. A state ends when one class has no viable hypothesis. Otherwise it is winnable in h reads iff some unused row wins for both answers in h−1. At any one state, considering just one unused representative of each identical row is exact: permutations of indistinguishable unused physical addresses give the same future game.

```js
const rows = [];
for (let i=0; i<5; i++) for (let j=i+1; j<5; j++) {
  const count = j-i===1 || j-i===4 ? 3 : 1;
  for (let k=0; k<count; k++)
    rows.push([0,...Array.from({length:5},(_,v)=>+(v===i || v===j))]);
}
function possible(depth) {
  const memo = new Map();
  function go(c, unused, h) {
    if (c[0]>2 || c.slice(1).every(x=>x>2)) return true;
    if (!h) return false;
    const key = [c.join(''),unused,h].join(':');
    if (memo.has(key)) return memo.get(key);
    const seen = new Set();
    for (let i=0; i<rows.length; i++) if (unused & (1<<i)) {
      const sig = rows[i].join('');
      if (seen.has(sig)) continue;
      seen.add(sig);
      const next = unused ^ (1<<i);
      const advance = b => c.map((x,j)=>Math.min(3,x+ +(rows[i][j]!==b)));
      if (go(advance(0),next,h-1) && go(advance(1),next,h-1)) {
        memo.set(key,true);
        return true;
      }
    }
    memo.set(key,false);
    return false;
  }
  return go(Array(6).fill(0),(1<<rows.length)-1,depth);
}
if (rows.length!==20 || possible(9) || !possible(10)) throw Error('budget');
```

## What would transfer back to the arithmetic?

Need a literal raw cell with the specified support on the five **ordered** merger-pair candidates, not merely a computable XOR of multiple raw cells. Even an exact matching of supports is insufficient if the error happens before the XOR and propagates to several edges. A useful next test is to form the candidate-support multigraph from one actual crop with known fault units and audit its cycles and parallel-edge ownership. The icosahedral multi-patch adaptive optimum is not asserted here. These are observation results, not Collatz descent or a degree-57 Moore construction.
