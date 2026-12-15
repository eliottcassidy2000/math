# For three or more new vertices, the pair-seam fault problem is an exact graph cut problem

A follow-up to the [full two-apex distance computation](https://github.com/eliottcassidy2000/math/blob/6bdcae63a00afb93d04c9ee3ea0408391dfc8614/research/tournament-two-apex-full-mod4-bank-exact-distance.md). Suppose r≥3 new vertices and k≥3 old vertices, with all within-shore arcs already trusted. There are N=rk unknown binary contacts. The physical seams realize any pair sum on these N contacts, plus the rectangular four-contact sums. The new results: **the full distinct-residual bank has exact distance 2rk−r−k**, and among pair-only fixed banks **exactly ceil(3rk/2)** reads are needed against one wrong reply. Against one erasure the exact pair-only price is rk+1.

## Why each pair is a legal seam

For two contacts with a common new endpoint, put that endpoint together with a spare old vertex and use the two old endpoints as the opposite duad. The two extra contributions are old-old and known. For a common old endpoint use a spare new vertex in the symmetric construction. For separate row and column indices, put each new endpoint with the *other* old endpoint. The extra contributions are one new-new and one old-old arc, both known. After subtracting those contributions the residue mod 4 is the exact sum in {0,1,2}. There is no variable sign change; orient the binary contact entries by the fixed label convention. The remaining distinct nonconstant masks are the full 2-by-2 rectangles from seams with two pure duads.

## Full bank distance and rigidity

A signed difference between two contact tables has h active sites with positive/negative counts P,Q, and N−h zeros. The number of distinct pair-sum reports that change is exactly
```
h(N−h) + binom(P,2) + binom(Q,2)
≥ h(N−h) + floor((h−1)^2/4).
```
For h≥2, use the concave lower polynomial h(N−h)+(h−1)^2/4−1/4. Its minimum on [2,N] is at least 2N−4 when N≥9 (check the endpoints). This is strictly greater than 2N−r−k. For h=1 the exact total is N−1 pair sums plus (r−1)(k−1) rectangles, equal to 2rk−r−k. Thus only single-contact differences minimize. This does not count extra duplicate physical seams as independent replicas.

## Sparse pair-only banks

Represent a bank by a simple graph G on the N contact sites, one edge per queried pair. For a difference with nonempty proper support U, every crossing edge of U changes its sum. For full support, put opposite signs on the two sides of a cut; precisely the monochromatic edges give changed reports. A cut lower bound need not be attained if the active side is not bipartite. The criterion used below is sufficient: edge connectivity at least D and every cut leaving at least D monochromatic edges imply distance at least D. Necessary facts used for optimality are minimum degree at least D (single-site flips) and at least D monochromatic edges in every cut (full-support flips). For the small deficient-degree cases below a disconnected component or one bridge with a bipartite side is not automatically harmless or fatal; the exact even-cycle and bicyclic lower bound only needs the full-support test and minimum degrees.

**One wrong reply (D=3).** The degree bound gives ceil(3N/2). For every even N≥12 start with the 12-vertex truncated tetrahedron: replace each K₄ vertex by a triangle and attach its three old edges at different corners. It is cubic and 3-edge-connected, and its four disjoint triangles require four monochromatic edges in any cut. Expanding any vertex of a cubic 3-edge-connected graph into a triangle preserves connectivity and never decreases this monochromatic deficit. For connectivity, a cut of size <3 cannot split the new triangle unless its two internal crossings are the only crossings; contracting to the triangle majority would then give a cut of size one in the old graph. For the deficit, a cut splitting the triangle pays one internal monochromatic edge and contraction to its majority can add at most one external monochromatic edge. Thus repeated expansions give all even sizes N≥12. For odd N≥13 subdivide one old edge and join the subdivision to an old vertex distinct from its endpoints. This adds two edges net, preserves 3-edge-connectivity (the lifted path cannot reduce crossings and the new singleton has degree three), and lowers the monochromatic deficit by at most one. The only smaller product with r,k≥3 is N=9. The fourteen-edge graph in the replay has edge connectivity three and maximum cut eleven, giving the exact threshold there too.

**One erasure (D=2).** At m=N, minimum degree two forces a union of cycles. If there are at least two odd cycles, the full-support condition holds, but **a whole even-cycle component can then be changed with alternating signs invisibly**. In fact any disconnected union of cycles with all components odd gives distance one: change one entire odd cycle, alternating signs except at one edge. Thus m=N is impossible. For odd N≥9, two odd cycles sharing one vertex have N+1 edges, edge connectivity two and monochromatic deficit two. For even N≥6, connect two disjoint odd cycles by a single bridge, choosing their lengths to sum to N. This gives N+1 edges and attains distance two even though edge connectivity is only one. To see sufficiency directly, a cut of its support crossing fewer than two edges must be either full support, which pays at least two monochromatic edges, or cross exactly one bridge, in which case it contains one whole odd cycle and pays at least one more internal edge. The graph is connected. For even N use disjoint odd cycles joined by a single edge or a longer path; for odd N use the figure-eight above. Consequently the pair-only one-erasure price is **N+1 at every batch size considered**.

These are exact optima **among pair-only banks**; asking a mixture of rectangles and pairs might reduce the fixed count further. Trusted internal arcs are not protected by this second-stage calculation.

Three archive guides: the [Petersen/Hamming one-lie budget](https://github.com/eliottcassidy2000/math/blob/d74d233721df64f6218480a5efb70f2c741a3c6a/research/tournament_two_apex_one_lie_exact_eight_and_column_swap_bound.md) suggested testing two opposing signed changes; the [interval-XOR cut certificate](https://github.com/eliottcassidy2000/math/blob/c43c7eeaae3a2e675422c157276569927e91a3a6/research/weil_gilbreath_singleton_apex_interval_xor_fault_cost.md) identifies the proper-support cut obstruction; and the [Platonic to Moore comparison](https://github.com/eliottcassidy2000/math/blob/682246a8cf8bd97efe95f1e059085c371a1055f9/04-computation/lrc14_platonic_tiling_recursion_codex_s141.py) supplies the literal tetrahedral transition used in the construction. These are binary tournament observation costs, not arithmetic descent.

```js
console.log((()=>{
function expand(N,E,v){
 const a=E.flatMap(([x,y])=>x===v?[y]:y===v?[x]:[]);if(a.length!==3)throw Error("degree");
 const F=E.filter(([x,y])=>x!==v&&y!==v),u=[v,N,N+1];for(let i=0;i<3;i++){F.push([u[i],a[i]],[u[i],u[(i+1)%3]]);}
 return F;
}
const cuts=(N,E)=>{let min=1e9,max=0;for(let q=0;q<2**(N-1);q++){let w=E.filter(([a,b])=>(q>>a^q>>b)&1).length;if(q)min=Math.min(min,w);max=Math.max(max,w);}return [min,E.length-max];};
let E=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)E.push([i,j]);
for(let v=0;v<4;v++)E=expand(4+2*v,E,v);
let n=12,ans=[];
for(;n<=18;n+=2){
 ans.push([n,E.length,cuts(n,E)]);
 const [[a,b],...R]=E,w=Array.from({length:n},(_,i)=>i).find(i=>i!==a&&i!==b);
 const F=R.concat([[a,n],[b,n],[w,n]]);ans.push([n+1,F.length,cuts(n+1,F)]);
 E=expand(n,E,0);
}
const F=[[1,6],[1,4],[3,7],[3,5],[0,4],[2,5],[0,7],[0,2],[6,8],[4,6],[5,8],[7,8],[0,1],[2,3]];
return {nine:cuts(9,F),ans};
})());
```
