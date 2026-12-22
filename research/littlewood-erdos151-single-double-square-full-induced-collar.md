# Fully pinched #151: all double-square clusters and active-pentagon singleton clusters are impossible

2026-12-22. Same physical hypothesis as the [fully pinched cubic module reduction](https://github.com/eliottcassidy2000/math/commit/974e71c644f300d0df36c14e4750b839c342007d): H is simple, triangle-free, cubic; every physical site is an H-edge with four high-face neighbors, four low arms (each actual distinct low edge has at most three pages), one extra center, and degree at most nine. Actual matchings and opposite pairings at each seam give the named return adjacencies of that reduction. This is a local exclusion in the reduced degree-nine setting, NOT an unrestricted proof of Erdős #151.

**Theorem.** No whole two-square cluster occurs in this setting, even with unrestricted pentagon contacts. A singleton square cannot have a pentagon meeting three or more of its vertices. The new step is to read all actual matchings in the induced one-neighbor collar, not merely grant a possible pentagon as a free deletion of a return.

## Complete collar geometry
In a cubic triangle-free H, squares sharing a vertex share an edge. Two squares in a cluster of exactly two have exactly one common edge (if they share a two-edge path there is a third square). Such a cluster is the six-vertex ladder: edges 01,02,23,31,04,45,51. The four ports 2,3,4,5 have one remaining neighbor each. For a singleton square the four corners are ports. No additional edge can join two vertices of either cluster, since their distances are at most three and any absent edge at distance two or three creates a triangle or a further square.

Record the partition of the four outside neighbor labels (all 15 partitions, ordered by first occurrence) and all edges between the distinct outside neighbors. Reject degree>3, triangles and any additional square touching the core (a wholly exterior square is permitted). This is an exhaustive necessary enumeration of the induced collar. It produces four single-square and twenty-one double-square charts. The remaining edges from an outside neighbor are distinct stubs with unknown ends; their matching bits are NOT guessed. For homogeneous labels here, every outside port neighbor is a genuine named vertex of H; stubs are edge-sites, not hypothetical new physical vertices. Distinct stubs cannot be the same H-edge since all edges between named vertices have been recorded. Their outer endpoints may coincide, and we never use those endpoints.

Enumerate two possible matchings at each fully named edge, including spokes and all actual edges between outside neighbors. At a fully named terminal pair every high-face intersection and all potential closing connectors are read: a connector must have both endpoints named, so no outside stub can be that connector. Thus a return which is neither high nor a known low requires an extra physical adjacency, even if an omitted side has arbitrary geometry. Symmetrize that requirement at both terminals. Only count extra-neighbor capacity at the original core edges and four spokes. A duplicate low arm would exhibit a square containing that site and its two connector edges. Every square through a core edge is inside the whole cluster; there is no square through a spoke. Hence all duplicate arms at the tested sites are captured by the known matchings. If d is the multiplicity loss of the known low list, at most 1+d additional distinct neighbors are available. Unknown ordinary closing labels may consume more capacity, not create more. The stub labels used in the low lists are distinct actual edges, independent of their remote ends.

Finally all high, known-low and named-return adjacencies on fully named edge-sites are forced. Reject K4 and any known low edge already having four common neighbors, or any edge having more than four. These are necessary tests even when the full physical graph contains other edges.

## Exact results

Columns: pentagon incidences I on the cluster witnessed in the collar; number of collar graphs; sewings; capacity survivors; K4-free survivors; page survivors.

```
single square
0    1     256     112   48  48
6    2    1024     128   16   0
12   1    1024      56    6   0

double square
0    4   18432       0    0   0
3    2    8192       0    0   0
5    4   32768       0    0   0
6    1    8192       0    0   0
7    2   32768       0    0   0
10   2   32768       0    0   0
12   4   12288       0    0   0
14   1   32768       0    0   0
24   1    2048       3    3   0
```

For the single square's I=0 row, **correction:** the [cluster-contact lemma](https://github.com/eliottcassidy2000/math/commit/c6e2b550c7ea28a0d2f3350a328fc79e33a04624) proves at least three incidences in total, not necessarily one pentagon meeting at least three cluster vertices. Such a pentagon must use a length-two path in the square and an edge between two distinct exterior neighbors (a four-vertex intersection would force a triangle or square through a spoke). It would therefore be present in the induced collar. Thus the I=0 row remains open: multiple pentagons meeting two core vertices may exist further out. A second-layer test is required.

For the double square all collar graphs are excluded unconditionally. The wholly exterior square chart (I=14) was inadvertently excluded by the initial cycle filter; retaining it adds 32,768 sewings, all failing capacity. The result is unchanged. The spectacular I=24 last case identifies opposite far port pairs, giving six pentagons with four cluster vertices each. The three remaining match registers 815,1269,767 in the displayed code's order all force known low edges with four common neighbors. No assumption of independent pentagons or free choices at exterior stubs is used.

The mixed cover identity remains valid, but the stronger c≤S/3 is conditional on eliminating the remaining singleton case. Double-square clusters are fully eliminated. The singleton's remote edge-only pentagons, three-square unions, larger clusters and partly pinched regimes remain.

## Reproducible independent replay
```js
function chart(E,m,safe){
 let A=Array.from({length:1+Math.max(...E.flat())},()=>[]);
 E.forEach(([u,v],i)=>{A[u].push(i);A[v].push(i)});
 let cap=0,free=0,page=0,w=[];
 for(let b=0;b<2**m;b++){
  let M=[],O=[],L=E.map(()=>[]),G=E.map(()=>new Set),R=E.map(()=>new Set);
  let contact=(i,j)=>E[i].some(v=>E[j].includes(v));
  let put=(i,j)=>{G[i].add(j);G[j].add(i)};
  for(let i=0;i<m;i++)for(let j=i+1;j<m;j++)if(contact(i,j))put(i,j);
  for(let e=0;e<m;e++){
   let [u,v]=E[e],p=A[u].filter(x=>x!==e),q=A[v].filter(x=>x!==e);
   M[e]={};O[e]={};
   for(let k=0;k<2;k++){let a=p[k],z=q[k^((b>>e)&1)],y=q[k^1^((b>>e)&1)];
    M[e][a]=z;M[e][z]=a;O[e][a]=y;O[e][y]=a;L[a].push(z);L[z].push(a);if(a<m&&z<m)put(a,z);
   }
  }
  for(let i=0;i<m;i++)for(let v=0;v<m;v++){let f=O[v][i];if(f===undefined||f>=m)continue;
   let x=M[f][v];if(x>=m||i===x)continue;put(i,x);
   if(contact(i,x)||L[i].includes(x))continue;R[i].add(x);R[x].add(i);
  }
  if(R.slice(0,safe).some((r,i)=>r.size>1+L[i].length-new Set(L[i]).size))continue;
  cap++;
  let K4=false;
  for(let i=0;i<m;i++)for(let j of G[i])if(j>i)for(let k of G[j])if(k>j&&G[i].has(k))
   for(let l of G[k])if(l>k&&G[i].has(l)&&G[j].has(l))K4=true;
  if(K4)continue;free++;
  if(G.slice(0,m).some((s,i)=>[...s].some(j=>[...s].filter(k=>G[j].has(k)).length>(L[i].includes(j)?3:4))))continue;
  page++;w.push(b);
 }
 return [cap,free,page,w];
}
function cycles(E,n,l){let A=Array.from({length:n},()=>[]);for(let [u,v]of E){A[u].push(v);A[v].push(u)}
 let out=[];for(let u=0;u<n;u++){function walk(P){let v=P.at(-1);if(P.length===l){if(A[v].includes(u)&&P[1]<v)out.push(P);return}for(let w of A[v])if(w>u&&!P.includes(w))walk([...P,w])}walk([u])}return out}
function run(core,ports,v0,squares){
 let parts=[];function rec(p,max){if(p.length===ports.length){parts.push(p);return}for(let i=0;i<=max+1;i++)rec([...p,i],Math.max(i,max))}rec([], -1);
 let stats={};
 for(let p of parts){let n=v0+1+Math.max(...p),base=[...core,...ports.map((v,i)=>[v,v0+p[i]])],extra=[];
  for(let i=v0;i<n;i++)for(let j=i+1;j<n;j++)extra.push([i,j]);
  for(let mask=0;mask<2**extra.length;mask++){
   let E=[...base,...extra.filter((_,i)=>(mask>>i)&1)],d=Array(n).fill(0);
   for(let[u,v]of E){d[u]++;d[v]++}
   if(d.some(x=>x>3)||cycles(E,n,3).length||cycles(E,n,4).filter(P=>P.some(v=>v<v0)).length!==squares)continue;
   let I=cycles(E,n,5).reduce((s,P)=>s+P.filter(v=>v<v0).length,0);
   let m=E.length,ext=n;for(let u=v0;u<n;u++)while(d[u]<3){E.push([u,ext++]);d[u]++}
   let r=chart(E,m,base.length),z=stats[I]??={graphs:0,tries:0,cap:0,free:0,page:0,w:[]};
   z.graphs++;z.tries+=2**m;z.cap+=r[0];z.free+=r[1];z.page+=r[2];if(r[3].length)z.w.push({p,mask,w:r[3]});
  }
 }return stats;
}
let S=run([[0,1],[1,2],[2,3],[3,0]],[0,1,2,3],4,1);
let D=run([[0,1],[0,2],[2,3],[3,1],[0,4],[4,5],[5,1]],[2,3,4,5],6,2);
console.log(S,D);
```

## Archive methods recovered
- [November marked return program and common three-port source](https://github.com/eliottcassidy2000/math/blob/9e5548e381608ada0efd051871f6bb4a4ee6615a/05-knowledge/results/ready_return_pentagon_20261103/return_program.py): build the full joint marked object before projecting either lane; the collar here implements both return and closing from the same chart.
- [September active-jet capacity at the (5,3) quartic boundary](https://github.com/eliottcassidy2000/math/blob/9e5548e381608ada0efd051871f6bb4a4ee6615a/05-knowledge/results/planar_jc48_sep08_five_three.md): a pole-degree balance must hold on the same component, not merely in aggregate. Here the exact page cap at the named low edge is stronger than summed neighbor capacity.
- [May S95 recursive tournament boundary](https://github.com/eliottcassidy2000/math/blob/9e5548e381608ada0efd051871f6bb4a4ee6615a/07-reflections/recursive-boundary-s95.md): separate labeled extension transfer from the forgotten-overlap bundle. Here partitions of remote endpoints are explicitly enumerated before matching bits; treating independent spokes as forever distinct would miss the last case.

These are shared proof moves, not formal equivalences between the three archive problems and #151.
