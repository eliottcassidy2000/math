# Petersen sheet sections and a sharp triangle-deletion repair

Atlas intake: [fixed ports and actual Petersen holonomy](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fixed-pole-fringe-and-petersen-odd-holonomy.md), [square-sum ports and the extremal divisor budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/square-sum-ports-and-extremal-divisor-budget.md), and [overlap transfer and graceful palette deficit](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/overlap-transfer-and-square-palette-deficit.md). The marked operators, rather than their fiber sizes, give alignment bounds and a sharp repair in the 45-edge Petersen host.

## A Petersen section can preserve exactly six of ten physical identifications

Represent a Petersen vertex by a duad on five labels; an edge is an unordered pairing of four labels, with the fifth as its base location. The line graph of the Petersen graph covers K5 by this projection: between two different base locations the contacts form a perfect matching. Indeed if an edge is marked by location i, the label j different from i belongs to one duad. Keep the other duad and replace j by i in the first. This is the unique incident edge marked by j.

Choose one of the three lifts over each base location. The induced graph has at most six edges: the full line graph is C4-free, since the original graph is cubic and has girth five. For clarity, a 4-cycle of edges in the line graph either traces an original 4-cycle, has three consecutive edges meeting at one vertex and forces an original triangle, or requires a degree-four original vertex. A C4-free graph on five vertices without a triangle has at most five edges: it is a forest or a chordless pentagon. If it has a triangle, each of the other two vertices can meet at most one of its vertices. Six edges thus require those two extras to meet each other and to attach to the *same* triangle vertex (distinct attachment points close a 4-cycle). The only equality graph is consequently the bowtie, i.e. two triangles sharing one center.

Every closed neighborhood in this line graph is a bowtie and is one section: the center and its four neighbors use the five distinct locations by the matching rule. Conversely the center uniquely determines a six-edge section. There are 15 of them. Thus at least four base edges fail to transport any one distinguished sheet, and this bound is sharp.

If all three sheets are marked simultaneously (a bijective three-coloring of each fiber), at most 18 of the 30 physical edges preserve their color. Equality holds for exactly five unlabelled palettes, or 30 labeled ones: pick a base location and color by the three closed neighborhoods of its lifts. Two sections centered in the same fiber are disjoint because the matchings are bijective. Two different-base centers are adjacent or have a common neighbor. For the latter assertion, one can use the determinant model below; it gives a unique common neighbor for all nonparallel distinct vectors. Thus equality forces all three centers to be in the same fiber. This tests alignment of a distinguished sheet and then of three distinct sheets. It does not transport Ogg names or identify their partitions with rational 2-rank.

Use [Ramanujan's determinant transport and cross-ratio calculation](https://github.com/eliottcassidy2000/math/commit/c0ba62490742b48a665217b8a39834ff1373f73e): it normalizes physical adjacency to det(v,w)=1 in F4² and shows that each simple base quadrangle lifts to one 12-cycle. This is an inherited transport result, distinct from the section and palette bounds here. Compare the [four-seam pentagon repair](https://github.com/eliottcassidy2000/math/commit/d71bd398b6c7e00362a21f985a3dfd696e9e3e7e), which changes transport to make cycles connected rather than maximizing physical agreements without changes.

The exact section histogram for 0 through 6 preserved edges is (6,0,90,60,0,72,15); it follows by choosing one of three pairings for each of the five missing labels and counting shared duads. The graceful palette link is the **criterion**: selections must satisfy actual incidences after projection, not merely have all component types. The Petersen bound does not imply a graceful palette bound.

## One triangle pays for exactly six new edges in the completed host

In Ramanujan's completed host H add the five fiber triangles to the physical graph. It is 6-regular on 15 vertices; every old edge has exactly one triangle and every old nonedge has codegree three. Thus it is cap-two saturated under additions alone. **Delete the three edges of any one triangle, and then add only old nonedges. Exactly six additions are possible, giving 48 edges in the cap-two graph at the same order.** This counts both triangle types (fiber and physical); it does not assume this host is extremal. Compare the local [paid two-link graft](https://github.com/eliottcassidy2000/math/commit/6106a32c832299bf3708eb19d177033bf10524ef) and the [neutral triple-bundle classifier](https://github.com/eliottcassidy2000/math/commit/7247d2733eb094ee33325d780218b35a3dbd15a7), where one attachment can exhaust an endpoint budget without exhausting the coarser pair budget.

**Upper bound.** An old nonedge with neither endpoint in the removed triangle still sees three old common neighbors, so it cannot be added. Each candidate has exactly one endpoint x in the removed triangle. Its other endpoint y was adjacent to at most one triangle vertex (any two already have their unique common neighbor in the triangle), so the nonedge loses at most one common neighbor when deleting the triangle. Each legal addition xy must therefore use exactly two surviving old edges at x to realize its two mandatory wedges. Those old edges still lie in their own unique triangles after deletion, so each has room for only one new wedge. The four surviving old edges at x can pay for at most two additions. Sum over the three x to get six.

**Witnesses and exact replay.** Projective symmetry is transitive on fiber triangles and on physical triangles: an ordered adjacent pair is an ordered determinant-one basis and SL2(F4) acts transitively on such bases. Thus it suffices to check one of each type. The canonical enumeration below verifies explicit witnesses and also counts 16 six-edge addition sets for each fixed triangle. Checks inspect all final edges, including new ones, for triangle coverage and the cap.

```js
const D=[],P=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)D.push((1<<i)|(1<<j));
for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(D[i]&D[j]))P.push([i,j,31^(D[i]|D[j])]);
const physical=(a,b)=>a[0]===b[0]||a[0]===b[1]||a[1]===b[0]||a[1]===b[1];
const A=P.map((a,i)=>P.map((b,j)=>i!==j&&(a[2]===b[2]||physical(a,b))));
const P5=[1,2,4,8,16].map(i=>P.filter(a=>a[2]===i));
const hist=Array(7).fill(0);
for(let k=0;k<243;k++){
  const S=P5.map((a,i)=>a[Math.floor(k/3**i)%3]); let e=0;
  for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)e+=physical(S[i],S[j]);
  hist[e]++;
}
if(JSON.stringify(hist)!=="[6,0,90,60,0,72,15]")throw Error("section histogram");
const common=(G,a,b)=>P.map((_,k)=>k).filter(k=>G[a][k]&&G[b][k]);
function count(t,W){
  const G=A.map(row=>row.slice());
  for(const x of t)for(const y of t)G[x][y]=false;
  const L=[];
  for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)
    if(!A[a][b]&&common(G,a,b).length<=2)L.push([a,b]);
  if(L.length!==24||W.some(([a,b])=>!L.some(([x,y])=>x===a&&y===b)))throw Error("candidates");
  const H=G.map(row=>row.slice());
  for(const [a,b] of W)H[a][b]=H[b][a]=true;
  let edges=0;
  for(let a=0;a<15;a++)for(let b=a+1;b<15;b++)if(H[a][b]){
    const d=common(H,a,b).length;
    if(d<1||d>2)throw Error("invalid witness");
    edges++;
  }
  if(edges!==48)throw Error("wrong edge count");
  function dfs(j,k){
    if(k===6)return 1;
    if(k+L.length-j<6)return 0;
    const [a,b]=L[j], C=common(G,a,b);
    let n=0;
    if(C.length<=2&&C.every(c=>common(G,a,c).length<=1&&common(G,b,c).length<=1)){
      G[a][b]=G[b][a]=true; n=dfs(j+1,k+1); G[a][b]=G[b][a]=false;
    }
    return n+dfs(j+1,k);
  }
  return dfs(0,0);
}
if(count([0,3,6],[[0,4],[0,10],[1,6],[3,7],[3,12],[6,14]])!==16||
   count([0,1,2],[[0,4],[0,8],[1,5],[1,10],[2,3],[2,14]])!==16)throw Error("repair census");
```

This is a sharp local repair on a fixed 15-vertex host, not a bound on extremal #600 graphs or a proof of either limit. At larger determinant covers the independent role of fiber completions and the budget left on surviving spokes should be checked separately.

## Cheapest deletion count: an exhaustive certificate

Deleting one or two old edges never permits *any* cap-two completion that omits exactly those edges and adds only old nonedges. The following check extends the replay above: it tries all 45 one-deletion choices and all 990 two-deletion choices. Restricting candidates by the old codegrees is sound because additions cannot remove already present wedges. Pruning when an addition violates cap two is hereditary; final coverage is checked also for surviving old edges whose original triangle disappeared. Every added edge is automatically covered: originally its three wedges use distinct edges at each endpoint, and at most two old edges were deleted. Together with the two explicit three-deletion witnesses, this makes three the minimum number of deleted old edges in a trade that beats 45. The lower bound here is computational, unlike the six-addition cap once a triangle is deleted.

```js
const old=[],miss=[];for(let i=0;i<15;i++)for(let j=i+1;j<15;j++)(A[i][j]?old:miss).push([i,j]);
const t=[[],[],[]]; let best=[0,0,0],wit=[];
function run(del,k){
 const G=A.map(x=>x.slice());for(const [a,b] of del)G[a][b]=G[b][a]=false;
 const L=miss.filter(([a,b])=>common(G,a,b).length<=2); 
 let mx=-1;
 function dfs(j,S){if(j===L.length){
   if(S.length<mx)return;
   for(const [a,b] of old)if(G[a][b]&&!common(G,a,b).length)return;
   if(S.length>mx)mx=S.length;
   if(S.length>best[k]){best[k]=S.length;wit[k]=[del,S];}
   return;
 }const [a,b]=L[j],C=common(G,a,b);
 if(C.length<=2&&C.every(c=>common(G,a,c).length<=1&&common(G,b,c).length<=1)){
   G[a][b]=G[b][a]=true;dfs(j+1,S.concat([L[j]]));G[a][b]=G[b][a]=false;
 }
 dfs(j+1,S);
 }
 dfs(0,[]);t[k][mx+1]=(t[k][mx+1]??0)+1;
}
run([],0);for(let i=0;i<45;i++){run([old[i]],1);for(let j=i+1;j<45;j++)run([old[i],old[j]],2);}
if(t[1][0]!==45||t[2][0]!==990)throw Error("unexpected completion");
```
