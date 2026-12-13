# Sharp spoke capacity for two rails with private rung tips

This extends the [six-spoke prism repair](https://github.com/eliottcassidy2000/each-problem/commit/3aa65f029711bcd1b279aacd72df2d0b020ddb1a) and is distinct from the [reciprocal-contact criterion](https://github.com/eliottcassidy2000/math/commit/80892749098a22ff64ba748c578efa424ca122e8). It does not assert that an arbitrary Erdős #600 extremizer contains the required rails or tips.

Let H be a simple n-vertex, m-edge one-page graph (each edge has exactly one triangle), with maximum degree Δ. Take two copies of H, join matching names by one rung each, and give each rung x0–x1 a private tip t_x adjacent to its two ends. There are no other edges. Let P be the support graph on the two rails including the rungs, but not the tips. The only permitted changes are insertions of previously missing tip-to-support edges.

**Exact capacity in the wide regime.** No more than 4m+2n spokes may be inserted with every old edge retained and every edge still covered by one or two pages. This upper bound is achieved if n≥2(Δ+1)^2+1, by a greedy marked induced-matching coloring. At saturation every support edge gains precisely one page; all tip edges, old and new, have exactly one. The threshold is sufficient, not asserted optimal. In the small prism H=K3, the exact capacity is six instead, and exactly four spoke sets attain it.

## Upper bound and exact saturation criterion

Each new triangle has one tip and one old edge of P. Each old edge of P already has one page and can take only one new page. Counting new spokes over new triangles gives
`number of inserted spokes ≤ 2(number of new triangles) ≤ 2|E(P)| = 4m+2n.`
For equality each support edge must have one new triangle, with exactly two inserted spokes; each spoke must occur in exactly one. Label each support edge by its new tip. Edges carrying one label therefore form an induced matching: common endpoints would repeat a spoke and any extra edge between their endpoints would create another page. Moreover every endpoint in the matching assigned to label x has to avoid the closed neighborhoods in P of x0 and x1. Equality permits no triangle with just one new spoke, which is what an adjacency to x0 or x1 would create. Conversely, any coloring with these two properties gives saturation: attach t_x to the endpoints of its matching. Its support neighborhood induces precisely its original rung and the induced matching. This characterization works at every finite width.

## A list-coloring construction

Put d=Δ+1. For a support edge uv, at most 2d−1 other-or-equal edges meet one of its endpoints. At most 2(d−1) distinct vertices lie in their combined open neighborhoods outside {u,v}, and each has at most d−1 edges not already counted in that first bound. Thus at most 2d²−2d other edges have an endpoint equal or adjacent to u or v. These are exactly the edges forbidden to share its induced-matching color. At most 2d labels are unavailable for uv itself: project the union of the two closed neighborhoods of u and v to base names. Greedy coloring now succeeds with n≥2d²+1 named colors.

Under the same exterior guard as the prism repair, the construction can be used inside a larger graph: keep the patch induced, and require every proposed spoke to have no old common neighbor outside it. A triangle with two new edges is already confined to the patch. The marked guard is not a conclusion about arbitrary high-codegree regions.

## The short cyclic move

Without a width assumption, orient each triangle of H cyclically; this orients each edge just once. For each nonisolated root x, attach t_x to one out-neighbor on the left rail and to one in-neighbor on the right. A tip gains at most one new neighbor on each rail, so its original spoke can gain only one page. An old rail edge is charged at most once since opposite directions are not both available on the same rail. The two choices cannot project to the same name, so old rungs gain no extra page. This gives two new edges per nonisolated root. Adding spokes to *all* out-neighbors is not sound: the old tip–root edge would run out of pages.

On H=K3, no tip can attach to both of its other rail vertices, since that would put three pages on its original spoke to that rail. Thus six is the absolute tip-to-rail maximum here. If all six are inserted, each rail assigns one outgoing choice to each of three roots, with no reciprocal choice because it would double-consume an old horizontal edge. The choices are exactly the two directed 3-cycles on each rail. Opposite choices leave the rungs at one page; equal choices add exactly one page on each rung and two pages on each inserted spoke. All four choices are valid.

## Exact construction controls

The following greedy guard implementation verifies all pages on 21 base points in seven triangle components, 105 base points in seven Petersen doily components, and three isolated base points. The resulting 3n-vertex hosts gain 126, 1470, and 6 edges, respectively.

```js
function check(n,E){
let B=Array.from({length:2*n},()=>new Set()),S=[];function insert(A,u,v){A[u].add(v);A[v].add(u)}
for(let l=0;l<2;l++)for(const[u,v]of E)S.push([l*n+u,l*n+v]);for(let x=0;x<n;x++)S.push([x,n+x]);for(const[u,v]of S)insert(B,u,v);
let A=[...B.map(s=>new Set(s)),...Array.from({length:n},()=>new Set())];for(let x=0;x<n;x++){insert(A,2*n+x,x);insert(A,2*n+x,n+x)}
let pool=Array.from({length:n},()=>new Set());for(const[u,v]of S){let c=-1;for(let j=0;j<n;j++){const W=[u,v,...B[u],...B[v]];if(W.some(w=>w%n===j||pool[j].has(w)))continue;c=j;break;}if(c<0)throw Error("no color");for(const w of [u,v]){pool[c].add(w);insert(A,2*n+c,w)}}
let pages=(u,v)=>[...A[u]].filter(w=>A[v].has(w)).length;
for(const[u,v]of S)if(pages(u,v)!==2)throw Error("support");
for(let x=0;x<n;x++)for(const v of A[2*n+x])if(pages(2*n+x,v)!==1)throw Error("spoke");
return {n,m:E.length,added:2*S.length,total:A.reduce((s,a)=>s+a.size,0)/2};}
const tri=Array.from({length:7},(_,j)=>[[3*j,3*j+1],[3*j+1,3*j+2],[3*j,3*j+2]]).flat();
const pairs=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)pairs.push((1<<i)|(1<<j));const doe=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)if(!(pairs[i]&pairs[j]))doe.push([i,j]);const dbl=Array.from({length:7},(_,k)=>doe.map(([u,v])=>[u+15*k,v+15*k])).flat();
const p=[check(21,tri),check(105,dbl),check(3,[])];
if(JSON.stringify(p.map(x=>x.added))!==JSON.stringify([126,1470,6]))throw Error("gain");
```
