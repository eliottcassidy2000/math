# Frozen repair distance: signed frustration and a sharp cycle budget

This continues [the exact clause repair reduction](https://github.com/eliottcassidy2000/math/blob/84eb7d9be1c672566dd7cc5783f5728d3bb12227/05-knowledge/results/nemenyi_erdos151_stretched_frozen_links_exact_repair_tails_20261212.md). Work only on the private subdivided link, not an ambient graph in which recoloring an old edge might spoil other triangles.

Discard inactive (nonalternating) paths. Each remaining edge e=uv of the kernel represents a forbidden pair (a_e,b_e), of XOR p_e=len(e)−1 mod 2. With edge recoloring costs, give the clause the minimum cost w_e on its path. Fixing endpoint bits x, each violated path requires at least one flip and is repaired by a least-cost flip, independently of all other paths. On length one the flip changes the forbidden pair but the old violating assignment now satisfies it. Thus exact repair cost is the minimum weighted violation count over endpoint assignments.

## Pair each assignment with its complement

In one connected active component let J(x) consist of edges with x_u xor x_v=p_e. Only these edges can be violated. Each edge in J(x) is violated by exactly one of x and its global complement. (The same statement includes pins represented by odd loops.) Hence the sum of the two repair costs is w(J(x)).

The sets J(x) are exactly the cut-space coset J(0) △ δ(S); for each such J, the assignments are uniquely determined up to global complement. Given either assignment, let B(J) be its weighted violations minus those of its complement. The exact optimum is
```
 min over J in J(0)+cut space of (w(J)−|B(J)|)/2.
```
Minimize independently on distinct active components. This retains the orientation imbalance discarded by unsigned frustration.

Let φ=min_J w(J), the cost of the least-frustrated parity assignment. Then repair ≤φ/2. Also φ≤w(E)−w(T) for any spanning tree T: choose bits so every edge of T has endpoint XOR opposite its forbidden XOR. This proves a sharp weighted upper bound by half the weight outside a maximum spanning tree. In unit costs a component of cycle rank r has repair at most floor(r/2).

## Rigidity at even-rank saturation

Suppose repair=k and cycle rank r=2k in a connected active kernel. Its prescribed preferred parities are the path lengths modulo two. **Every cycle has odd sum of preferred parities.** If a cycle were even, put all but one of its edges in a spanning tree; the remaining edge then also agrees with the preferred parity. This gives at most r−1 frustrated edges and at most k−1 repairs. This argument also applies to loops and doubled edges.

Therefore an even-rank saturated component is a cactus: a theta violates the odd-cycle condition because its three cycles sum to zero over F2. A connected multigraph with no theta has only edge or cycle blocks. In rank four, any noncactus active link needs at most one repair. The general rank bound is attained by odd petals about one terminal, half pinning it to each bit (with one additional pin on either side if the rank is odd).

## Why keeping only the cheapest parity cut fails

The following five-terminal example lists (u,v,a,b):
```
[[0,1,0,0],[0,2,1,0],[0,3,1,1],[1,2,1,0],[1,3,0,1],[1,4,1,0],[2,3,0,1],[3,4,1,1]]
```
Of the 32 endpoint assignments, the minimum |J| is 2. Every minimizer or its complement violates one clause. Yet assignment 5 (little-endian endpoint bits) has |J|=3 and violates none. This is an exact example where optimizing the cut cost and then choosing a global phase misses the repair optimum. To realize the example in a triangle-free link, use alternating paths of length three for equal forbidden pairs and length two for unequal forbidden pairs.

Replay:
```js
const E=[[0,1,0,0],[0,2,1,0],[0,3,1,1],[1,2,1,0],[1,3,0,1],[1,4,1,0],[2,3,0,1],[3,4,1,1]], rows=[];
for(let x=0;x<32;x++){
 let f=0,c=0;
 for(const [i,j,a,b] of E){
  const u=(x>>i&1)^a, v=(x>>j&1)^b;
  if(u===v){f++;if(u===0)c++;}
 }
 rows.push([x,f,c]);
}
const f=Math.min(...rows.map(r=>r[1]));
if(f!==2 || Math.min(...rows.filter(r=>r[1]===f).map(r=>r[2]))!==1 || rows[5][2]!==0)throw Error("wrong comparison");
```
