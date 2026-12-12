# A subdivision lift for robust odd binary cross-cuts

**Proved, December 12, 2026.** The optimum for losing one complete row or column and one additional flagged quartet report is ceil(3mn/2) for all m,n at least 2 except the 2×2 board, on which no distinct-read bank works. The genuinely new piece here is an **if and only if row-extension rule** that preserves the budget. [Euler](https://github.com/eliottcassidy2000/math/commit/c321a715a799cfcd567eca69663f9c49f780c6a5) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/185b38827af15541c2f0e3407d348d3143c384e3) concurrently obtained the same odd-board optimum by repairing holes in near-matchings. This proof instead subdivides a selectable family of old vertical reports and allows arbitrary placement of the new row's pair/triple gadgets.

## Subdivision rule

Use the graph model and degree lower bound in the [even-sided proof](https://github.com/eliottcassidy2000/math/commit/40e30716f2b5a3590c4c57736e3cf493ef14b358): legal reports are rook edges, and after removal of any row or column the graph must be connected and bridgeless. Take any parent with that property. Choose one vertical edge in each column, and subdivide it by a new cell in that column. In the new row add any graph whose components have at least two vertices. Call the selected old edges S. Then the lifted graph works **if and only if the parent minus S is connected and bridgeless**.

* Losing the new row gives precisely the parent minus S. This proves necessity and deals with that loss.
* Losing a column leaves a subdivision of the parent's graph after that loss, plus edges in the new row. Subdivision preserves connectedness and bridgelessness; added edges between existing vertices cannot hurt.
* Losing an old row leaves a subdivided connected bridgeless core, plus new cells on the selected edges that met the lost row. Each such cell has one surviving edge into the core. Temporarily contract the core. In the resulting multigraph, each component of the new-row graph either contains a core vertex, or has at least two vertices, all attached to the core. Each dangling vertex's attachment has a bypass via any other vertex of its component. Every within-row edge also has a bypass via the core, unless it can already be bypassed within its component: if it cuts the component into two parts then both parts have a route to the core. This proves bridgelessness in the lifted graph, since the core itself is bridgeless.

For odd n, use (n−3)/2 disjoint pairs and one three-cell path. This adds n+(n+1)/2 reads. Starting at degree three on the parent, the lift has exactly one degree-four cell (the triple center), which can be prescribed arbitrarily in the new row. No spacing or avoidance condition on the pairings is needed.

## Parents at every odd shape

For odd m,n at least 5, first use m−1 rows. As in the even-sided proof, the row labels are infinity and the residues modulo q=m−2. A column of type a uses the matching F_a, pairing infinity to a and x to 2a−x otherwise. Any two distinct types with a−b a unit form a spanning cycle. Use the sequence of column types 0,0,1,1,2 cyclically, truncated after n columns. The earlier even-sided proof only needs three distinct types before a deletion. Select different edges from the first two F_0 copies and different edges from the first two F_1 copies; select arbitrary edges in later columns. Removing the selected edges leaves all horizontal row cycles and a representative of every edge of F_0 and F_1. The quotient on rows contains their Hamilton cycle. Thus it is connected and bridgeless, and so is the parent minus S. (With internally bridgeless row cycles, contracting those rows preserves the bridge test for inter-row edges.)

For n=3, orient the board so m is the other side. Use types 0,1,c with c=(q+1)/2, all pairwise differences units. When q≥9, remove from the respective types the edges (infinity,0), (3,q−1), (4,q−3). The cycle F_0 ∪ F_1 is ordered infinity,0,2,−2,4,−4,…,q−1,1,infinity. The two removals cut it into paths P from 0 to 3 (starting 0,2,q−2) and Q=(q−1,1,infinity). The third matching retains the links (0,1),(2,q−1),(c,infinity) and the chord (q−2,3). The middle two links close Q with the part of P from 2 to c, the first link bypasses 0–2, and the chord covers the rest of P from q−2 to 3. Here c is on P strictly after its second vertex. Consequently all the edges of these paths and links belong to cycles in one connected graph, and any additional matching edges cannot introduce bridges. At q=7, remove (infinity,0),(4,5),(2,6) instead: the same two-type cycle leaves P=(0,2,5) and Q=(4,3,6,1,infinity), and the third type closes Q and joins the two P endpoints to different Q vertices.

The remaining 3×3, 3×5 and 3×7 banks are supplied explicitly below. The 2×2 exception is immediate: after a line disappears there is literally only one legal quartet read left on its two cells. This is a relative measurement theorem, not a recovery of the global complement or an absolute section estimate.

## Replay

The exact bridge test below replays 120 odd shapes through 31 and certificates for 2,126,040 possible line/report deletions. No search is required to replay the three stored seeds.

```js
const seeds={"3":[[3,4],[3,6],[6,8],[0,2],[0,3],[0,1],[1,2],[5,8],[0,6],[4,5],[7,8],[2,5],[4,7],[1,7]],"5":[[10,13],[0,1],[12,14],[2,7],[2,12],[9,14],[0,3],[5,7],[1,3],[8,13],[0,4],[11,13],[5,6],[3,8],[1,11],[2,4],[5,10],[10,14],[4,9],[11,12],[6,8],[6,9],[7,12]],"7":[[19,20],[3,5],[9,11],[9,12],[15,19],[8,11],[16,18],[4,6],[2,16],[10,12],[7,12],[10,17],[2,9],[0,1],[2,4],[7,14],[16,17],[14,18],[1,6],[8,10],[3,17],[14,15],[8,13],[0,4],[1,3],[11,18],[2,5],[0,7],[15,20],[5,19],[6,13],[13,20]]};
function build(m,n) {
 if(m===3 && n in seeds)return seeds[n];
 if(n===3 && m in seeds)return seeds[m].map(e=>e.map(x=>(x% m)*3+Math.floor(x/m)));
 const q=m-2, c=(q+1)/2, E=[];
 const same=(x,y,a,b)=>Math.min(x,y)===Math.min(a,b)&&Math.max(x,y)===Math.max(a,b);
 let types=n>=5?[0,0,1,1,2]:[0,1,c], removed;
 if(n===3)removed=q===7?[[q,0],[4,5],[2,6]]:[[q,0],[3,q-1],[4,q-3]];
 for(let i=0;i<m-1;i++)for(let j=0;j<n;j++)E.push([i*n+j,i*n+(j+1)%n]);
 for(let j=0;j<n;j++){
  const a=types[j%types.length], F=[[q,a]];
  for(let x=0;x<q;x++){const y=(2*a-x+q)%q;if(x<y)F.push([x,y]);}
  const chosen=n>=5 ? F[j===1||j===3?1:0] : removed[j];
  if(!F.some(([x,y])=>same(x,y,...chosen))) throw Error("not a parent edge");
  for(const [x,y] of F)if(same(x,y,...chosen))E.push([x*n+j,(m-1)*n+j],[y*n+j,(m-1)*n+j]);else E.push([x*n+j,y*n+j]);
 }
 const z=(m-1)*n;E.push([z,z+1],[z+1,z+2]);for(let j=3;j<n;j+=2)E.push([z+j,z+j+1]);
 return E;
}
function check(max=31) {
 let boards=0,cases=0;
 for(let m=3;m<=max;m+=2)for(let n=3;n<=m;n+=2){
  const E=build(m,n), N=m*n;
  if(E.length!==Math.ceil(3*N/2)||new Set(E.map(([x,y])=>[Math.min(x,y),Math.max(x,y)].join())).size!==E.length||E.some(([x,y])=>x===y||(Math.floor(x/n)!==Math.floor(y/n)&&x%n!==y%n)))throw Error([m,n,"not a rook bank"]);
  const adj=Array.from({length:N},()=>[]);E.forEach(([x,y],e)=>{adj[x].push([y,e]);adj[y].push([x,e]);});
  for(let b=0;b<m+n;b++){
   const active=x=>b<m?Math.floor(x/n)!==b:x%n!==b-m;
   const tin=new Int32Array(N), low=new Int32Array(N);let t=0;
   function dfs(x,p){tin[x]=low[x]=++t;for(const [y,e] of adj[x])if(e!==p&&active(y)){
    if(tin[y])low[x]=Math.min(low[x],tin[y]);else{dfs(y,e);low[x]=Math.min(low[x],low[y]);if(low[y]>tin[x])throw Error([m,n,b,e]);}
   }}
   dfs(adj.findIndex((_,x)=>active(x)),-1);
   if(t!==(b<m?(m-1)*n:m*(n-1)))throw Error([m,n,b,"disconnected"]);
   cases+=E.filter(([x,y])=>active(x)&&active(y)).length;
  }boards++;
 }return {boards,cases};
}

console.log(check());
```
