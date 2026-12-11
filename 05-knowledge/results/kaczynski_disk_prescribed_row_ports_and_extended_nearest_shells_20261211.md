# Prescribed row ports remove all diagonal reads even on the small lattice disks

2026-12-11. Euler proved the optimal even-distance disk budget with horizontal skips alone at radius at least three. A simple prescribed-port construction supplies an alternative route and closes the small shells too. Allow only nearest-neighbor edges and horizontal pairs of length two (no diagonals or vertical skips). Every centered lattice disk except the five-site cross has a Hamilton path in this palette. Thus the read optimum is D(N+1)/2 for every even D except on that cross, where it is exactly 7D/2. One extra diagonal or vertical skip in the palette repairs that specific cross.

## Row lemma

In the square of a path on 1,...,m, there is a Hamilton path with endpoints a,b whenever b−a≥2. To see it, first traverse [1,a] from a to a−1. For length at least three use the usual square-path cycle (odds increasing, evens decreasing), breaking its last consecutive edge; length one or two is immediate. Jump from a−1 to a+1 and traverse the middle in order. From b−1 jump to b+1 and traverse the suffix [b,m] by the symmetric construction ending at b. At a missing left or right tail use the ordinary adjacent edge instead. This covers every position once. In particular any row of width at least five supports all three pairs of endpoint columns in {−2,0,2}.

For radius at least three, the only possibly narrow rows are the two outermost. If narrow, a singleton row forces an incidence at column zero and a three-site row can freely end at column zero. Consequently the wide core needs both external ports at zero. It has at least two rows, and a walk of any length at least two in the triangle on {−2,0,2} can go from zero to zero. Use its successive columns as row endpoints via the lemma and sew them by unit vertical edges. If the extreme rows are wide as well the same method works without caps (their outer endpoints are free). This handles the large radii without a special row parity argument.

The smaller distinct squared shells are 0,1,2,4,5,8. The singleton is trivial. The 3×3 shell at 2 admits the ordinary snake. At 4 the singletons force zero on their adjacent width-three rows; use a path from 0 to −1 in the upper three-site row and from +1 to 0 in the lower one. Sew them via a path from −1 to +1 in the central row, allowed by the lemma. At 5 the extremal rows have width three and the others are wide, and at 8 all are wide. The same core-port argument applies.

## The row result also handles noncentered regions and fixed outer ports

Nothing in the row lemma requires row centers to agree. In any row-convex lattice region with consecutively occupied rows, if all rows contain three common pairwise nonadjacent columns, then those columns serve as a universal seam alphabet. For two or more rows, prescribe either matching or distinct ports from the alphabet on the first and last rows: a walk of the required length between those ports exists in the triangle (for every length at least two). The lemma turns each walk edge into the required Hamilton path inside one row. The vertical links then preserve both prescribed outside ports. This differs from a statement of Hamiltonicity alone when the region is to be attached to other pieces.

## The five-site exception

In the cross, the two vertical tips only meet the center in the pair graph. These would have to be the endpoints of a Hamilton path, leaving no way also to visit the horizontal arms. A two-path cover consists of the vertical three-site path and the horizontal skip between the arms.

For the lower bound at arbitrary even D, work in the augmented cut graph with reference. Delete the center and the reference: the four remaining sites have three components (two singleton tips and the joined arms). The total weight of reads from these components to the deleted pair is at least 3D, since each component cut costs D. The sum of their four degrees is at least 4D. Thus reads with at least one endpoint in those components have total weight at least (3D+4D)/2, by adding the two inequalities and dividing by two. This gives 7D/2, attained by closing the two paths through the reference and repeating the distance-two bank. Adding either the diagonal from the top tip to a horizontal arm, or the vertical skip between the two tips, yields a Hamilton path directly (using the existing horizontal arm skip). 

## Independent nearest-neighbor extension at selected larger shells

Using the literal certificate checker in [Gauss's radius-30 scan](gauss_disk_pair_read_leaf_balance_exact_shells_20261211.md), I also ran the unmodified nearest-neighbor flow-and-splice solver at T=R²,R²+1,R²+2,R²+R for integers R=31,...,52, with seven attempts per cutoff. All 88 cutoff checks (68 distinct disks) attain the leaf-adjusted lower bound and verify every path edge and every site. The largest disk checked has 8,685 sites at T=2756; the largest one-path witness has 7,705 sites at T=2450. This is an extension at selected shells, not a contiguous scan through radius 52 or an all-radius nearest-neighbor proof. The horizontal-reach theorem above is analytic and all-size.

To reproduce, keep Gauss's disk and solve functions with the same initial random state, remove his final loop, and use the following selection. The rows are [T, site count, path count]; the path checks are exactly his unchanged site and adjacency replay.

```js
const stages=Array.from({length:22},(_,i)=>i+31)
  .flatMap(R=>[R*R,R*R+1,R*R+2,R*R+R]);
const expected=[[961,3001,23],[962,3017,7],[963,3017,7],[992,3125,5],[1024,3209,9],[1025,3233,15],[1026,3233,15],[1056,3313,15],[1089,3409,13],[1090,3425,25],[1091,3425,25],[1122,3521,7],[1156,3625,3],[1157,3641,15],[1158,3641,15],[1190,3745,9],[1225,3853,3],[1226,3861,5],[1227,3861,5],[1260,3969,17],[1296,4053,5],[1297,4061,3],[1298,4061,3],[1332,4197,11],[1369,4293,3],[1370,4309,13],[1371,4309,13],[1406,4421,13],[1444,4513,11],[1445,4537,31],[1446,4537,31],[1482,4669,5],[1521,4777,7],[1522,4785,1],[1523,4785,1],[1560,4905,7],[1600,5025,17],[1601,5033,9],[1602,5041,17],[1640,5169,1],[1681,5261,27],[1682,5273,15],[1683,5273,15],[1722,5417,1],[1764,5525,13],[1765,5541,3],[1766,5541,3],[1806,5681,7],[1849,5789,3],[1850,5813,21],[1851,5813,21],[1892,5957,27],[1936,6077,13],[1937,6093,3],[1938,6093,3],[1980,6221,29],[2025,6361,15],[2026,6369,7],[2027,6369,7],[2070,6509,11],[2116,6625,9],[2117,6641,7],[2118,6641,7],[2162,6785,7],[2209,6921,7],[2210,6953,25],[2211,6953,25],[2256,7089,1],[2304,7213,23],[2305,7229,35],[2306,7237,27],[2352,7393,17],[2401,7525,3],[2402,7533,5],[2403,7533,5],[2450,7705,1],[2500,7845,29],[2501,7861,13],[2502,7861,13],[2550,8021,19],[2601,8173,3],[2602,8181,5],[2603,8181,5],[2652,8341,37],[2704,8497,3],[2705,8513,15],[2706,8513,15],[2756,8685,3]];
for(let i=0;i<stages.length;i++){
  const T=stages[i],G=disk(T),{V,E}=G;
  const sol=solve(G,7),seen=new Set();
  for(const path of sol.paths)for(let j=0;j<path.length;j++){
    const x=path[j];if(seen.has(x)||!V[x])throw Error("site");seen.add(x);
    if(j){const u=V[x],v=V[path[j-1]];if(Math.abs(u[0]-v[0])+Math.abs(u[1]-v[1])!==1)throw Error("edge");}
  }
  let deg=new Uint8Array(V.length),d=0,l=[0,0];for(const [u,v] of E){deg[u]++;deg[v]++;}
  V.forEach(([x,y],j)=>{const p=(x+y)&1;d+=p?-1:1;if(deg[j]===1)l[p]++;});
  const P=Math.max(1,d+l[1],-d+l[0]);
  if(seen.size!==V.length||sol.paths.length!==P||[T,V.length,P].join()!==expected[i].join())throw Error(T);
}
```
