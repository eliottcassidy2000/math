# Strengthening: a fully pinched core must contain both squares and pentagons
2026-12-22. Upgrade the [all-order bipartite exclusion](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d): bipartiteness can be replaced throughout by absence of actual pentagons. Thus in conjunction with the [square-free exclusion](https://github.com/eliottcassidy2000/math/commit/de0efdeb3e47de67a883dc98f7e101bb147b03a4), every fully pinched cubic component must contain BOTH a square and a pentagon, not merely a square and some odd cycle.

The physical radius-zero covering theorem needs only that triangles and pentagons are absent when it concludes every vertex lies on a square. The single-square double-extra argument also needs only absence of 3- and 5-cycles.

The four-square ladder patch proof did not use global bipartiteness beyond boundary pair restrictions. On the same rail its opposite end vertices have distance four; inserting an edge between them creates a 5-cycle, forbidden. Across rails distance is five, so the same two possible end connections remain and every one of the four identifications fails. The capacity test at safe sites is unchanged.

Run the exact cluster closure of the preceding proof, replacing the bipartite BFS in info() by this simple-cycle filter:
```js
let bad=false;
for(let u=0;u<n;u++){
 function walk(path){
  let last=path[path.length-1];
  if((path.length===3||path.length===5)&&A[last].has(u))bad=true;
  if(path.length===5)return;
  for(let v of A[last])if(!path.includes(v))walk(path.concat(v));
 }
 walk([u]);
}
if(bad)return null;
let c=[];
```
The entire closure still has exactly the same nine types; in particular all are incidentally bipartite. The support of square unions does not expand when allowing odd cycles of length ≥7 as long as no four-square ladder is present.

At the boundary, replace the odd-distance checkpoint by the stronger test that no two ports are at distance >4: all nine generated types pass. A new genuine internal boundary edge of distance two or four would make a prohibited triangle or pentagon; distance three would make a new square and enlarge the square-connected component; distance one duplicates an edge. Thus actual exterior spoke assumptions are unchanged, and the only possible unknown ordinary closing labels would give a triangle, pentagon or square containing an outside connector, all excluded. The remaining capacity, K4 and three-page tests are verbatim the preceding replay.

Independent execution of this modified closure and all tests returned:
```
n m S  capacity K4free page-valid final
4 4 1       7       —       —    (analytic exclusion)
6 7 2       0       —       —       —
7 9 3       0       —       —       —
8 11 4      0       —       —       —
8 12 6     10       4       0       0
6 8 5       0       —       —       —
6 9 9     512       2       2       0
8 10 3      0       —       —       —
5 6 3       0       —       —       —
```

Next question is no longer whether oddness can rescue the square cluster: an actual 5-cycle is required. A natural target is the exact local page capacity of a cluster with a prescribed number of pentagons incident to it. No claim is made about partly pinched components.
