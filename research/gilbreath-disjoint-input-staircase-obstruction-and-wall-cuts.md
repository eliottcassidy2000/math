# Nonoverlapping input staircases fail even where the orange cells clear the guard

This models the pictured top-anchored staircase literally: a tile with top interval [a,b] contains all difference cells (i,t) with a≤i≤i+t≤b. An orange cell means height at least 2 in the unshifted half-gap triangle (ordinary difference at least 4). The strict outer guard is i>c t, unless stated otherwise. We do not consider arbitrary translated or rotated triangles, or tiles permitted to cover a cell without containing its inputs.

## Exact infinite covering criterion

Associate to each orange cell its input interval I=[i,i+t]. A whole causal tile contains that cell iff its base contains I. If two input intervals share a top cell, their tiles cannot be different in a cell-disjoint cover. Transitively merge all overlapping intervals. The smallest possible tile for one component is the hull [a,b] of its intervals. Thus a cell-disjoint cover by finite causal staircases avoiding the guard exists **iff every overlap component is bounded and its hull satisfies a>c(b−a)**. If it exists, the hulls are the unique inclusion-minimal cover, and minimize total cell area: grouping two separated hulls only adds cells. The only place the proposed outer line could come nearest one tile is its apex, because i≥a and t≤b−a. The same obstruction applies to literal geometric interior-disjointness whenever the forcing intervals overlap in positive-length top segments and have positive depth. In that convention contacts at a single endpoint need not force a merge.

There is also an exact test for a separation cut between top indices k,k+1. No orange interval crosses it iff **both boundary rails** [i,k+1] for i≤k and [k,j] for j≥k+1 are binary. All other crossing intervals have both parents crossing and follow by closure of {0,1}. A finite cover by tiles alone does not supply such rails at infinitely many locations; an infinite disjoint finite-tile cover would require an unbounded set of certified separation cuts (and the hull-slope test still has to hold). In particular it would supply infinitely many fixed columns binary at every positive depth. This is a substantially different assertion from an orange-free exterior.

## Actual obstruction, not a conjectural prime example

Starting at the half-gap 3→5 (index 0), the orange cells (22,7) and (23,7) have heights 3 and 4. Both strictly clear i=3t. Their input intervals [22,29] and [23,30] overlap across a segment of length six. Any nonoverlap cover therefore has a single tile containing [22,30]; it contains (22,8), which crosses the guard (22<24). This argument survives permissive edge-touching, and allowing equality on the outer boundary does not help. It does not imply that (22,8) is orange.

The same failure occurs under a **unit-slope** guard. With geometric interiors interpreted literally, use the positive-depth orange intervals and merge only positive-length overlaps. In the first 788 actual half-gaps there is a connected component with hull [393,787], giving apex depth 394 at column 393. The positive-length merging variant is deliberately weaker than cell-disjointness, so this also refutes the latter. The picture's finite crop cannot certify this later obstruction.

## Ports, not just occupancy

The [closed knight-tour ghost test](https://github.com/eliottcassidy2000/math/blob/b5b09a744ed4a02ee4768b15fcf8f325923ffc1a/05-knowledge/results/nim39_fraction_dynamics_20261210/KNIGHT.md) already distinguishes set decomposition from legal gluing at endpoints: individually eligible ghost subsets can fail when their ports are joined. Here there is an even stronger interval fact: overlapping inputs cannot occupy distinct tiles at all. A colored overlay can retain two different ancestry records on the same input segment, but then it is not a global nonoverlapping tiling. A partition that is supposed to support the stronger prime staircase needs either different tile semantics or a different boundary, not merely more colors on the forbidden geometry. This does not refute the [one-cell boundary reduction](https://github.com/eliottcassidy2000/math/blob/966b7bcbced0d18d07113475fffad4b49e6f9f6b/research/gilbreath-opposite-staircase-boundary-complete.md), which permits the causal cones to overlap.

## Replay

```js
const P=[];
for(let p=3;P.length<789;p+=2)if(P.every(q=>q*q>p||p%q))P.push(p);
let a=P.slice(1).map((p,i)=>(p-P[i])/2),F=[], check={};
for(let t=0;a.some(x=>x>=2);t++){
 for(let i=0;i<a.length;i++)if(a[i]>=2&&t>0)F.push([i,i+t,a[i]]);
 if(t===7)check=[a[22],a[23]];
 a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));
}
F.sort((u,v)=>u[0]-v[0]||v[1]-u[1]);
const H=[];
for(const [l,r] of F){
 if(!H.length||l>=H.at(-1)[1])H.push([l,r]);
 else H.at(-1)[1]=Math.max(H.at(-1)[1],r);
}
if(check.join()!=="3,4"||!H.some(([l,r])=>l===393&&r===787))
 throw Error(JSON.stringify({check,H}));
```

Numerically the plot's two conspicuous near-corners at (21,7) and (24,8) are not needed for the first two-cone obstruction: the two selected witnesses each have strictly positive room before the line.