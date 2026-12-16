# A degree-57 trade needs at least 67 changed lines in total

**Conditional, fixed labeled edge-rooted grid.** Extend the [30-row and 30-column bound](https://github.com/eliottcassidy2000/math/blob/71a685cbeaf13afac3735a4b643bb2c26000e490/research/moore57-grid-trades-at-least-thirty-lines.md). If two completions differ on R rows and C columns, then R+C≥67. If R=30, then C≥49, and if also C<56, **all 435** matchings between affected rows must change. These are bounds on differences of two completions, not on the existence of even one.

## Two cancellation counts must share a single static rectangle

Use B and B' for the adjacency matrices of the two grids, D=B'−B. Let x=56−R and y=56−C. A static line contains no changed cell. At any changed cell v, let P be its set of gained neighbors and M its lost neighbors. Write s=|P|=|M|; each occupies s distinct rows and columns, with the same row set and same column set as its counterpart. The earlier argument gives
```
  max(x,y)+2 ≤ s ≤ min(R,C)−1.
```
It uses B'D+DB+D=0: for every unchanged cell w, its number of B'-neighbors in P equals that in M. For any p∈P, the two M-sites with its row or column are distinct (P∩M is empty) and cannot share a grid neighbor with p. Any other m∈M can share at most one neighbor with p, by the absence of 4-cycles. So at most s−2 unchanged witnesses can be adjacent to p and an m.

Each p has exactly one neighbor on each static row and exactly one on each static column. All those neighbors are witnesses by cancellation. The overlap of these two sets has size at least max(0,x+y+2−s), and every member of the overlap is a cell of the x×y static rectangle. No such cell can witness two different p: two members of P already share v as a B'-neighbor, and a static cell is not v. Thus at least
```
  s · max(0,x+y+2−s)
```
cells of the rectangle are used by v's cancellation witnesses.

There is a further disjoint reservation. Because a witness neighbors both v's gained neighbor p and a lost neighbor, it cannot be a direct B'-neighbor of v (that would give a triangle with p). But v's own static-row and static-column neighbors, x and y in number, all lie among the 55−s neighbors it keeps. Their overlap therefore contributes at least x+y+s−55 direct neighbors in the rectangle. Another lower bound on its direct neighbors is max(0,x+y+3−min(R,C)): by reciprocity v is itself some other changed cell's gained neighbor, so it must supply that many static-rectangle witnesses in that cell's test. Consequently for *every* changed v,
```
 s · max(0,x+y+2−s)
   + max(0, x+y+s−55, x+y+3−min(R,C)) ≤ xy.
```
Keeping the direct-neighbor reservation matters: when R=C=33, the unreserved witness test would allow s=32. At that s all 23 common neighbors must lie in the rectangle, so the true demand is 512+23>529.

## Integer boundary, with exact replay

Take R≤C by symmetry. The minimum C not excluded for R=30,31,32,33 is respectively 49,41,37,34. Later R≥34 already forces R+C≥68. The first pair not excluded with the smallest possible sum is (33,34); no realization is asserted. When R=30, any unchanged column makes s=28 impossible: x=26 and each p would need y witnesses, so 28y>26y. Every changed cell therefore uses s=29 and has a changed edge in every other changed row. Choose any changed cell in each affected row, proving all 435 blocks change.
```js
const ok=(R,C)=>{
 const x=56-R,y=56-C;
 for(let s=Math.max(x,y)+2;s<Math.min(R,C);s++)
  if(s*Math.max(0,x+y+2-s)
     +Math.max(0,x+y+s-55,x+y+3-Math.min(R,C))<=x*y)
    return true;
 return false;
};
const Cmin=[];
for(let R=30;R<=33;R++){
 let C=R;while(C<=56&&!ok(R,C))C++;
 Cmin.push(C);
}
if(Cmin.join()!=="49,41,37,34")throw Error("boundary");
```
Compare the [two-deleted-row read](https://github.com/eliottcassidy2000/math/blob/84ecec1596886e9581da1d5454320298ef635c70/research/moore57-two-deleted-rows-marked-resolvent-cycle-type.md): its spectral data come from retaining one line family. The extra obstruction here uses both and charges direct versus two-step routes to disjoint slots, much as the [397-coclique profiles](https://github.com/eliottcassidy2000/math/blob/a334e7b4a92970a0fbfb3e60251c78fb3ec85a66/research/ramanujan_moore57_grid397_row_column_defect_rigidity.md) come from intersecting two marginal supports rather than summing them independently.
