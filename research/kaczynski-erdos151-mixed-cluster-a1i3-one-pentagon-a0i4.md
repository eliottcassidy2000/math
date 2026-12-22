# Two more mixed cluster frontiers: (a,i)=(1,3) and one-pentagon (0,4)
2026-12-22. Complement [Shannon's (0,3) exclusion](https://github.com/eliottcassidy2000/math/blob/48776effc522bf8ae8f0f7e9d431fb903a8abee5/research/shannon-erdos151-three-incidence-overlap-tight-ladder.md). Here a=2s+2−v is square-volume slack and i the number of pentagon incidences at cluster vertices, with multiplicity.

**Results.** (a,i)=(1,3) is impossible. Also (a,i)=(0,4) cannot arise from one pentagon meeting four cluster vertices; its only remaining shape is two pentagons each contacting the cluster in two vertices. The fully pinched minimum-counterexample assumptions remain essential.

## Shared reduction
i≤4 forbids a pentagon entirely within the cluster. A same-rail end chord of a four-square ladder would create a pentagon entirely within the cluster, so the ladder capacity exclusion still applies. Therefore the [exact nine-type square-cluster closure](https://github.com/eliottcassidy2000/math/commit/c61306eceb82c8cd91256e4b546b972ee792016d) is unchanged. For a=1 the sole type is the seven-vertex, nine-edge, three-square corner of a cube. For a=0 the types are ladders of one, two, or three squares.

A pentagon whose intersection with the cluster consists of three vertices must intersect in a length-two path: at every shared vertex, its two edges and the square's two edges intersect by cubic degree, and a 3-vertex graph of min degree≥1 is a path unless triangular (forbidden). For four vertices, the pentagon intersects in a length-three path (remove its one outside vertex); any additional chord between those cluster vertices makes a triangle. Path endpoints have degree two within the cluster, since their pentagon edges leave it.

## a=1, i=3
The three-square corner of a cube has symmetric ports 1,5,6 in the following graph:
```
01 12 23 03 05 45 34 26 46
```
Every pair of ports has a unique two-edge path; choose 1-0-5 by symmetry. Add the exterior three-edge path 1-7-8-5. Its two vertices and the remaining cold port 6 need a third edge: attach stubs 6-9,7-10,8-11. No internal stub pairing is possible: 7-8 is already an edge, while 6-7 and 6-8 would produce a new square touching the cluster. Shared outside endpoints of distinct stubs do not alter adjacency to tested internal sites (their endpoints are all in the cube corner, with degree already saturated). All closing labels at a tested internal site are known except possibly a connector through cold port 6. But an internally named return whose unknown ordinary connector uses that cold spoke would create a triangle, square touching the cluster, or a pentagon touching 6. All forbidden (the only pentagon contact is 1,0,5). Similarly no duplicate closer can be attributed to the cold spoke, since it would require a new square. Thus count novel neighbors on all nine cluster edge-sites, not merely those with both endpoints having three internal seams. The exact 12-bit chart excludes all 4096 choices.

## a=0, one pentagon with i=4
For a one-square ladder, a three-edge path with four cluster vertices lies around three sides of the square; a new outside common neighbor of the endpoints makes a triangle along the fourth side. For the two-square ladder, two opposite-rail end ports have three distinct length-three paths, corresponding to which rung is used; attaching their common outside neighbor would generate three different pentagons touching the cluster instead of one. No same-rail pair is distance three, and a length-three path between adjacent vertices would again force a triangle.

For the three-square ladder, the only length-three path between nonadjacent degree-two endpoints is a rail from one end to the other (opposite rails have even distance). By symmetry connect 0 and 6 to a new vertex 8. Stubs are 1-9,7-10,8-11. They cannot pair internally: 1-7 would produce another pentagon, and 1-8 or 7-8 would create a triangle. The only unknown ordinary connector at an internal edge-site is via a cold spoke 1-9 or 7-10, which would need a forbidden square or a pentagon containing a cold port, so the complete internal-site capacity bound holds. The 12-bit replay again excludes all 4096 cases.

## Reproducible check
Use chart(E,m,safe,false) from the [finite square-cluster closure proof](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d), with the following two exact inputs and safe-site selections. The chart routine returns [capacity survivors,K4 survivors,page survivors,final survivors], and both outputs are [0,0,0,0] with no K4 or page tests applied.
```js
const cases=[
 {E:[[0,1],[1,2],[2,3],[0,3],[0,5],[4,5],[3,4],[2,6],[4,6],[1,7],[7,8],[5,8],[6,9],[7,10],[8,11]],m:12,k:9},
 {E:[[0,1],[2,3],[4,5],[6,7],[0,2],[1,3],[2,4],[3,5],[4,6],[5,7],[0,8],[6,8],[1,9],[7,10],[8,11]],m:12,k:10}
];
for(const {E,m,k} of cases){
 const r=chart(E,m,E.map((_,i)=>i<k),false);
 if(r[0])throw Error('survivor '+r);
}
```
This leaves exactly one kind of zero-slack frontier at cost a+i−2=2: a=0,i=4 realized by two distinct pentagons with one shared edge each, possibly sharing outside vertices. The next test must retain those outside identifications, rather than treating the two contacts as independent.
