# Cactus double-fiber lifts reduce exactly to paying for two marks per odd cycle

Extend [Erdős's path/cycle frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/d81c10b62416fcead6c87564e188c9d277f07950/abstract-concepts/witt-two-bit-double-fiber-path-cycle-frontier.md). Fix base vectors with no distance-one pair and let G be their distance-two graph. Prescribe singleton sites S; all other sites receive two children in Q₂ suffixes, as in [Euler's domino reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/91b2a3353352324353153406afc29ee11ddc5c03/sources/split-witt-two-coordinate-double-fiber-domino-descent.md). A double has one internal contact; a singleton is isolated. Thus the total is 2|V|−|S| centers with |S| marks.

**Theorem.** If G is a cactus (each block is an edge or a simple cycle), the lift is feasible iff each odd cycle contains at least two sites of S. Hence the maximum number of centers is exactly 2|V|−τ₂, where τ₂ is the minimum size of a twofold transversal of the odd cycles. The weighted problem, with independently prescribed nonnegative costs for downgrades, is solvable by a two-state dynamic program on the block-cut tree.

**General gluing formula.** For any graph G of pure distance-two constraints, not only a cactus, and fixed S, the number of exact labelled suffix assignments is
```
4^(−sum_v (b_v−1)) prod_B Z_B
```
where B runs over blocks (include isolated vertices as singleton blocks), Z_B is the number of assignments on that block with the given single/double types, and b_v counts incident blocks. In particular no extra obstruction remains after the block tests. This expression counts the suffix assignments, with no quotient by global suffix symmetries.

## Proof

Along a distance-two edge, the two suffix sets must be disjoint. A singleton has four possible point labels, a double four square edges. The dihedral group of the suffix square acts transitively on both sets. Thus in a legal block with articulation v of either type, all four possible labels at v have the same number Z_B/4 of extensions, even if that count is zero. Root the block-cut tree at a block. Each child block can first be solved and rotated/reflected to match the one already assigned articulation, including its physical point or domino. Multiplying the conditional counts proves the formula; each gluing along a previously assigned articulation divides by four. The other labels in the parent block never enter this child. This is the one-port case, unlike cycles in a multiple-port routing graph.

Bridges and even cycles lift all-double by alternating complementary dominoes, then replacing any chosen domino by just one of its endpoints. Odd cycles require two singletons and admit any prescribed pair by Erdős's theorem. Further singletons are again made by deleting a domino endpoint. These give precisely the block feasibility tests. A dynamic program gives each vertex two costs conditioned on its type, accumulating costs from child blocks. At an odd-cycle block choose among the two child-state costs with the quota that two singleton vertices appear, counting the parent's state. This quota can be managed with an accumulator 0,1,2 (capped at 2); bridges and even cycles have no quota. Assign each vertex's own cost only once. This computes an optimal marked lift and its chosen sites in time linear in the size of the block-cut tree and the sum of block lengths.

## Explicit geometry and shared-mark savings

Every finite cactus can actually occur as the induced distance-two graph on a binary base with no distance-one pairs. A cycle of length l uses the l weight-two vectors supported on consecutive coordinate pairs of an l-cycle (its line graph is again that cycle). Translate by one word to send the attaching vertex to zero. A bridge uses 00 and 11. Attach each fresh block with new, disjoint coordinates by placing its nonzero vectors over the existing attaching vertex. Any old site other than the attaching site then differs in at least two old coordinates as well as at least two fresh ones, so no unintended edges appear. Map the coordinates to distinct arc-edit coordinates of a large enough tournament if a tournament carrier is desired. This is an embedding of the constraint geometry, not a claim about all tournament orientations.

A bouquet of k≥1 odd cycles uses exactly k+1 singleton sites: choose the shared articulation and one private site per cycle. Without the shared site the cycles are disjoint for marking purposes and demand 2k. More generally if every site belongs to at most two odd cycles, form their intersection graph T. Then τ₂=2k−ν₂(T), where ν₂ is the largest number of selected intersection edges with degree at most two. Indeed, choose exactly two witnesses on each cycle from any feasible marking. An articulation used twice yields an edge of a degree-two subgraph, and the number of distinct used witnesses is 2k minus the number of twice-used articulations. Conversely realize any selected intersection edges by marking the corresponding articulations, then fill missing slots arbitrarily. A chain of k odd cycles meeting successively at distinct sites has τ₂=k+1. This exactly prices the sharing, rather than charging two fresh bits to every odd cycle.

## Replay

The small replay compares the criterion to a direct suffix search in 2,560 marking patterns, including bouquets, chains and bridges.

```js
const examples=[
 [[0,1,2],[0,3,4],[0,5,6],[6,7,8]],
 [[0,1,2],[2,3,4],[4,5,6],[6,7,8]],
 [[0,1,2,3,4],[2,5,6,7],[6,8]],
 [[0,1,2,3,4],[4,5,6],[6,7,8]],
 [[0,1,2,3],[3,4,5,6],[6,7,8]]
];
const trials=[];
for(const blocks of examples){
 const n=1+Math.max(...blocks.flat()),nbr=Array.from({length:n},()=>[]);
 for(const C of blocks)for(let i=0;i<(C.length===2?1:C.length);i++){
  const a=C[i],b=C[(i+1)%C.length];nbr[a].push(b);nbr[b].push(a);
 }
 const assigned=new Uint8Array(n);
 for(let S=0;S<(1<<n);S++){
  const U=Array.from({length:n},(_,i)=>S>>i&1?[1,2,4,8]:[3,5,10,12]);
  function test(left){
   if(!left)return true;let cur=-1,R;
   for(let i=0;i<n;i++)if(!assigned[i]){
    const dom=U[i].filter(x=>nbr[i].every(j=>!(x&assigned[j])));
    if(!dom.length)return false;
    if(cur<0||dom.length<R.length){cur=i;R=dom;}
   }
   for(const x of R){assigned[cur]=x;if(test(left-1)){assigned[cur]=0;return true}}
   assigned[cur]=0;return false;
  }
  const fit=blocks.every(C=>C.length%2===0||C.filter(i=>S>>i&1).length>=2);
  if(test(n)!==fit)throw Error([blocks,S]);
 }
 trials.push(1<<n);
}
if(trials.reduce((a,b)=>a+b)!==2560)throw Error(trials);

```

This is a finite lifting and counting result, not cross-prime descent.
