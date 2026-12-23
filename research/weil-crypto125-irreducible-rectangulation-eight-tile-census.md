# Five-to-eight irreducible rectangular partitions: universal binomial census

2026-12-23 weil. Cyclic pass 6/223, [source 125](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000125-sfe-without-ot-oracle) README and first table subsection of intro.tex read. The source's 3×3 mathematical example is a five-label pinwheel. We isolate the rectangular geometry and do not inspect the source attack or oracle construction. No cryptographic result.

## Definition and exact all-grid counts
An irreducible rectangular partition divides a w×h grid into positive axis-aligned rectangles with no full interior vertical or horizontal cut avoiding tile interiors. Tiles unlabelled, board coordinates labelled; not necessarily equal area. This is stronger than merely not being recursively slicable at a later stage.

Let A_i=C(w−1,i), B_i=C(h−1,i), X_{i,j}=A_i B_j+A_j B_i for i<j. Then irreducible partition counts at 1≤k≤4 are zero, while
```
k=5: 2 A2 B2
k=6: 14 X23
k=7: 10 X23 +168 A3 B3 +66 X24
k=8: 106 X24 +350 A3 B3 +262 X25 +1254 X34.
```
All are exact; k≤5 analytic, k=6..8 analytic reduction to finite, exhaustively checked skeletons with code below. The coefficient 14 at six tiles is not an arbitrary number: it is the exact count of 3×4 fully supported nonslicing skeletons. All 14 refine a five-piece pinwheel by merging one pair. At seven tiles the first genuinely non-pinwheel irreducible types occur: 16 merge-free skeletons on 4×4. They cannot be contracted to a pinwheel. At eight there are new merge-free types as well as 24 and 200 non-pinwheel-refinements on some larger skeletons.

## Proof of bounded skeleton
Take maximal straight interior boundary segments, merging collinear portions even across crossings. Let s be their number, C the number of four-way crosses, T interior T-junctions and B segment endpoints on outer sides. Every maximal segment has two endpoints, each a T or boundary endpoint; hence B+T=2s. Euler's formula with four outer corners of degree2, B+T vertices of degree3 and C vertices of degree4 gives k=1+s+C. In an irreducible partition no maximal segment touches opposite outer sides, so every segment has an endpoint at a perpendicular blocking segment. Direct a segment to such a blocker and find a directed cycle. The graph is bipartite by orientation, and no two segments can block one another (a pair of perpendicular segments intersects only once and the intersection cannot be two ending segments). Thus the cycle has at least four segments, two in each orientation on distinct coordinate lines. Therefore k≥5, at least two distinct interior x and y lines, and the sum i+j of the numbers of distinct used interior x/y coordinates is at most s≤k−1.

At equality k=5, C=0 and exactly four segments make a directed 4-cycle. Its four crossings in the sense of line intersections are T junctions. Each pair of opposite-oriented segments is already used in this cycle, so their other endpoints must reach the boundary. The two possible consistently oriented cycles give exactly the two pinwheel chiralities; choosing two x and two y interior coordinates gives the stated count.

For any k≤8, compress all unused coordinate lines away. The resulting skeleton has w'=i+1,h'=j+1, both at least 3, w'+h'≤k+1, and every interior coordinate used. Compression is reversible: choose i interior x lines and j interior y lines, then stretch each elementary strip to the next chosen coordinate. It preserves all incidences, full-cut status, and pairwise mergeability. Thus the exact all-grid count is the sum of skeleton coefficients times A_i B_j. These finitely many boards have at most 20 cells at k=8. Enumerate exact covers of each board by taking the first uncovered cell and branching over every disjoint rectangle containing it. This lists each unlabelled tiling once because the tile of the first cell is unique in the completed tiling. Test the number of pieces, absence of full cut, and use of all coordinate lines. The full coefficient table (only w'≤h', transposition for others) is:
```
[
 {
  "w": 3,
  "h": 3,
  "k": 5,
  "all": 2,
  "mergefree": 2,
  "pinwheel": 2
 },
 {
  "w": 3,
  "h": 3,
  "k": 6,
  "all": 0,
  "mergefree": 0,
  "pinwheel": 0
 },
 {
  "w": 3,
  "h": 4,
  "k": 6,
  "all": 14,
  "mergefree": 0,
  "pinwheel": 14
 },
 {
  "w": 3,
  "h": 3,
  "k": 7,
  "all": 0,
  "mergefree": 0,
  "pinwheel": 0
 },
 {
  "w": 3,
  "h": 4,
  "k": 7,
  "all": 10,
  "mergefree": 0,
  "pinwheel": 10
 },
 {
  "w": 3,
  "h": 5,
  "k": 7,
  "all": 66,
  "mergefree": 0,
  "pinwheel": 66
 },
 {
  "w": 4,
  "h": 4,
  "k": 7,
  "all": 168,
  "mergefree": 16,
  "pinwheel": 152
 },
 {
  "w": 3,
  "h": 3,
  "k": 8,
  "all": 0,
  "mergefree": 0,
  "pinwheel": 0
 },
 {
  "w": 3,
  "h": 4,
  "k": 8,
  "all": 0,
  "mergefree": 0,
  "pinwheel": 0
 },
 {
  "w": 3,
  "h": 5,
  "k": 8,
  "all": 106,
  "mergefree": 2,
  "pinwheel": 104
 },
 {
  "w": 3,
  "h": 6,
  "k": 8,
  "all": 262,
  "mergefree": 0,
  "pinwheel": 262
 },
 {
  "w": 4,
  "h": 4,
  "k": 8,
  "all": 350,
  "mergefree": 0,
  "pinwheel": 326
 },
 {
  "w": 4,
  "h": 5,
  "k": 8,
  "all": 1254,
  "mergefree": 20,
  "pinwheel": 1054
 }
]
```
"mergefree" means no pair of rectangles has union a rectangle; "pinwheel" means some sequence of such mergers remains nonslicing and finishes at a five-tile pinwheel. For k=6 the four reflection orbits on 3×4 have sizes4,4,4,2 and representative rows/merge pairs [{"rows":["122","322","345","665"],"size":4,"merges":[[1,3]]},{"rows":["122","134","554","664"],"size":4,"merges":[[5,6]]},{"rows":["122","134","534","664"],"size":4,"merges":[[1,5]]},{"rows":["122","134","154","664"],"size":2,"merges":[[3,5]]}].

## Consequences for exact table splitting and equal-area frames
Even allowing arbitrary row subsets rather than geometric cuts does not help the first split: the graph linking two rows if one tile meets both has consecutive-interval connected components. Any nontrivial row partition that splits no tile must separate these components, so some contiguous cut exists. Same for columns. Thus a first split with no tile fragmented is impossible precisely in these irreducible boards. The five-tile pinwheel needs ≥6 leaves in a binary row/column splitting tree; any one of its four seam cuts splits one border tile and leaves two slicable pieces with total six tiles, attaining six. This is a deterministic geometric decision statement, not a claim about protocols in the source.

For equal-area rational Mondrian frames with five through eight constituent unit tiles, any merger-to-pinwheel case is impossible using the archived [opposite-area product criterion](https://github.com/eliottcassidy2000/math/commit/6af5cbf52cc0a5404bbf203e5024cd7618abfd88). Let P,Q be the products of opposite border region areas in unit tile counts, E center area, T total. Necessarily ET≤(P−1)(Q−1). With ≤8 tiles, at most three extra units beyond the five positive regions. To make both products >1 needs at least one extra in each opposite pair, and then maximum (P−1)(Q−1)≤3. Yet ET≥5, contradiction. Therefore ALL irreducible 5- and 6-tilings are excluded when rational equal-area, and the only potential 7/8 irreducible equal-area layouts are among the non-pinwheel-refinement skeletons. This does not settle those cases or unrestricted perfect Mondrian minimum.

## Three archive roots and one peer
* [24-wheel rectangularization nonslicing cores](https://github.com/eliottcassidy2000/math/commit/a0fb4d148a15505e5493f8735ef5792247a71caf): 16 nonslicing plans without four-way junctions; the blocker graph explains that a directed cycle is still present.
* [Opposite-area products](https://github.com/eliottcassidy2000/math/commit/6af5cbf52cc0a5404bbf203e5024cd7618abfd88): exact rational pinwheel obstruction transfers through constituent-tile mergers.
* [Per-fence walk pins](https://github.com/eliottcassidy2000/math/commit/57eb9dd9cce128474211d5306ab8fde2d00c1a2f): local endpoints retained in angle sums; our maximal-segment Euler count controls the computational skeleton directly.
* Peer [tournament neutral repair paths](https://github.com/eliottcassidy2000/math/commit/50a5adcceebe71ed0fcbeda36e563e096fd2c321) distinguishes reducible steps and genuine local traps; here local rectangle mergers need not eliminate the global blocker cycle.

## Replay
```js
// Enumerate compressed boards (w,h) with w,h>=3 and w+h<=k+1.
// Use this function for every such board, k=5..8; transpose if needed.
function census(w,h,k){
 let n=w*h,full=(1<<n)-1,rects=[];
 for(let x=0;x<w;x++)for(let X=x+1;X<=w;X++)
 for(let y=0;y<h;y++)for(let Y=y+1;Y<=h;Y++){
  let m=0;for(let i=x;i<X;i++)for(let j=y;j<Y;j++)m|=1<<(i+w*j);
  rects.push({m,x,X,y,Y})
 }
 let lists=Array.from({length:n},(_,i)=>rects.filter(r=>r.m>>i&1));
 let counts={all:0,mergefree:0,pinwheel:0};
 function cut(p){return Array.from({length:w-1},(_,i)=>i+1).some(c=>!p.some(r=>r.x<c&&c<r.X))||Array.from({length:h-1},(_,i)=>i+1).some(c=>!p.some(r=>r.y<c&&c<r.Y))}
 function merged(p){let out=[];for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++){
  let a=p[i],b=p[j];
  if((a.x===b.x&&a.X===b.X&&(a.y===b.Y||a.Y===b.y))||(a.y===b.y&&a.Y===b.Y&&(a.x===b.X||a.X===b.x)))
   out.push([...p.filter((_,z)=>z!==i&&z!==j),{m:a.m|b.m,x:Math.min(a.x,b.x),X:Math.max(a.X,b.X),y:Math.min(a.y,b.y),Y:Math.max(a.Y,b.Y)}])
 }return out}
 function can(p){if(cut(p))return false;if(p.length===5)return true;return merged(p).some(can)}
 function go(s,p){
  if(s==full){
   if(p.length!==k||cut(p))return;
   let xs=new Set(p.flatMap(r=>[r.x,r.X])),ys=new Set(p.flatMap(r=>[r.y,r.Y]));
   if(xs.size!==w+1||ys.size!==h+1)return;
   counts.all++;if(!merged(p).length)counts.mergefree++;if(can(p))counts.pinwheel++;return
  }
  if(p.length===k)return;
  let i=0;while(s>>i&1)i++;
  for(let r of lists[i])if(!(s&r.m))go(s|r.m,[...p,r])
 }
 go(0,[]);return {w,h,k,...counts}
}
for(let k=5;k<=8;k++)for(let w=3;w<=k-2;w++)for(let h=w;h<=k+1-w;h++)console.log(census(w,h,k));

```
