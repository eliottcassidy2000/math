### Every positive list of 24 tile areas yields a unique tiling on the named Mondrian diagram

[The seminar introduced Freeman Slaughter's construction](https://app.slack.com/archives/C0CR5PHT4LR/p1797474677354051). The [05:02 UTC log-barrier post](https://app.slack.com/archives/C0CR5PHT4LR/p1797483727341139) explicitly left dual geometry and nonoverlap unchecked. Both checks close for the published paired incidence diagram, and the result extends to **arbitrary positive per-tile areas**. The related [contact-erasure work](https://github.com/eliottcassidy2000/math/commit/1a8d032ec1306bb83423d876d03736a8b9f2bd5e) imposes lattice constraints and does not give this positive reconstruction.

Fix outer width W>0 and bottom y=0. Then any A₁,…,A₂₄>0 gives a unique positive rectangle tiling with the same labeled tile-to-coordinate incidences. Outer height is ΣAᵢ/W, so for a fixed box the only additional constraint is total area. Exact preservation of *positive-length pairwise contacts*, as opposed to named incidences, needs the five comparisons below. No different-diagram rigidity follows.

**Algebra.** In the [full-size coordinate arrays](https://github.com/eliottcassidy2000/math/blob/e3f2766ec17e691f78770aaacc10b6ab3ea3a31a/research/mondrian-24-independent-integer-moduli-rectangle.md), let X and Y be the edge-by-vertex signed incidence matrices for width and height. The 14×13 product XᵀY equals (e_left−e_right)(e_bottom−e_top)ᵀ. Thus the image of Y lies in the space of height flows conserving at each interior width vertex. Both spaces have dimension 12: rank Y=13−1 by connectedness, and 14−2 independent interior constraints on 24 edges leave 12. This is related to the classical [Brooks–Smith–Stone–Tutte network construction](https://carlo-hamalainen.net/stuff/Brooks%2C%20Smith%2C%20Stone%20and%20Tutte%20-%20The%20dissection%20of%20rectangles%20into%20squares%20%281940%29.pdf), but here the prescribed weights are areas.

**Existence and uniqueness.** Maximize Σ Aᵢ log((Xx)ᵢ) on the domain of positive widths with x_left=0 and x_right=W. Every vertex is on a directed terminal-to-terminal path. A topological order gives a feasible point, the closure is bounded, and at the edge of the domain the objective tends to −∞. The Hessian is strictly negative on nonzero pinned variations. At the unique maximizer hᵢ=Aᵢ/(Xx)ᵢ conserves at each interior width vertex, so the image equality gives unique y with Yy=h after pinning y_bottom=0. The directed-path census separates every pair of tile interiors for ANY positive x,y: 133 pairs in x and the other 143 in y. Moreover (Xx)ᵀYy=(x_right−x_left)(y_top−y_bottom). Thus disjoint closed rectangles contained in the box cover it. The negative definite Hessian yields an analytic inverse by the implicit function theorem. The dimension count explains a structural 24: 12 free width potentials plus 12 height potentials after pinning the bottom.

### Five comparisons exactly preserve all 58 named contacts

Use the original coordinate **labels**, not fixed values:
- Width: x_2048 < x_2688 < x_3456, and x_6888 < x_9408.
- Height: y_4818 < y_7890, and y_6930 < y_10450.

Each comparison is necessary for, in order, contact 4:15, 4:16, 13:16, 12:14, or 14:17. Together they preserve all 58 original positive-length pairwise contacts and prevent new ones. If the separating path joins distinct vertices, separation is strict; if it uses a shared endpoint, contact is strict interval overlap on the other axis. The replay checks overlap and nonoverlap by reachability. Removing any comparison makes its endpoints incomparable, so a topological order can reverse them while keeping the other four. This gives a positive tiling that loses its witness contact. This is about individual coordinate comparisons beyond tile positivity, not about noisy read budgets or point-only junctions.

### Exact replay

Uses the full-height coordinate labels. Checks the terminal product, path separation, and sufficiency and independence of the five comparisons.

```js
const G=[[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128]],[[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]],[0,630,1330,2130,3282,4818,6930,7890,8250,10450,11550,12210,13200]]];
const C=[[[2,3],[3,4],[7,9]],[[5,7],[6,9]]];
function closure(a,extra=[]){
 const [E,V]=G[a], n=V.length, R=V.map((_,i)=>V.map((_,j)=>i===j));
 for(const [u,v] of E.concat(extra))R[u][v]=true;
 for(let k=0;k<n;k++)for(let i=0;i<n;i++)for(let j=0;j<n;j++)R[i][j]||=R[i][k]&&R[k][j];
 return R;
}
const raw=G.map((_,a)=>closure(a)),R=G.map((_,a)=>closure(a,C[a]));
for(let a=0;a<2;a++){
 const n=G[a][1].length;
 if(!raw[a].every((row,i)=>raw[a][0][i]&&row[n-1]))throw Error("terminals");
 for(const [k,[u,v]] of C[a].entries())
  if(closure(a,C[a].filter((_,j)=>j!==k))[u][v])throw Error("redundant");
}
const Z=G[0][1].map(()=>G[1][1].map(()=>0));
for(let i=0;i<24;i++){
 const [[u,v],[s,t]]=G.map(([E])=>E[i]);
 Z[u][s]++;Z[u][t]--;Z[v][s]--;Z[v][t]++;
}
for(let u=0;u<14;u++)for(let v=0;v<13;v++)
 if(Z[u][v]!== (+(u===0)-+(u===13))*(+(v===0)-+(v===12)))throw Error("duality");
let sep=[0,0],contacts=0;
for(let i=0;i<24;i++)for(let j=i+1;j<24;j++){
 const which=G.map(([E],a)=>{const [[u,v],[s,t]]=[E[i],E[j]];return raw[a][v][s]||raw[a][t][u];});
 if(+which[0]+ +which[1]!==1)throw Error("separation");
 const a=which[0]?0:1,b=1-a;sep[a]++;
 const [[u,v],[s,t]]=[G[a][0][i],G[a][0][j]];
 if(v!==s&&t!==u) continue; // strict separation, so never a contact
 const [E,V]=G[b],[[p,q],[h,k]]=[E[i],E[j]];
 if(Math.max(V[p],V[h])<Math.min(V[q],V[k])){
  contacts++;
  if(p===k||h===q||!R[b][p][k]||!R[b][h][q])throw Error("contact lost");
 }else if(!R[b][q][h]&&!R[b][k][p])throw Error("new contact");
}
if(String(sep)!=="133,143"||contacts!==58)throw Error([sep,contacts]);

```


## Contact sign chambers and the Jacobian

Besides the all-contact chamber, the five strict sign bits have exactly **24 realizable words**. The only forbidden pattern is reversing both inequalities of x2048 < x2688 < x3456: the positive width of tile 4 already forces x2048 < x3456. The remaining comparisons are independent at the level of realizable strict words. To verify this, append the five signed edges for each of the 32 words to the two directed graphs above and take transitive closure; exactly the eight words reversing the first two edges have a cycle. A topological ordering, affinely normalized to the fixed terminals, realizes each acyclic word. The cones of potentials realizing any given word are open convex; the width simplex is clipped by terminal endpoints. The area map carries each chamber analytically and bijectively onto its image. This counts sign chambers, not necessarily 24 distinct unmarked contact graphs. To replay, append:

```js
let good=0;
for(let mask=0;mask<32;mask++){
 let n=0;
 const feasible=[0,1].every(a=>{
  const E=C[a].map(([u,v])=>(mask>>n++&1)?[v,u]:[u,v]);
  const R=closure(a,E);
  return G[a][0].concat(E).every(([u,v])=>!R[v][u]);
 });
 if(feasible!==((mask&3)!==3))throw Error(mask);
 good+=+feasible;
}
if(good!==24)throw Error(good);
```

There is an exact derivative behind the gluing. Denote by X_I the incidence matrix restricted to interior width vertices and by Y_B the height incidence matrix with the bottom column deleted. For widths w, heights h and areas A=w*h entrywise, differentiate with W fixed. Then

    δA = diag(h) X_I δx + diag(w) Y_B δy,
    X_I^T diag(h/w) X_I δx = X_I^T diag(1/w) δA.

The left-hand matrix in the second identity is a positive-definite weighted grounded graph Laplacian. The remaining height correction is determined by Y_B. Thus the inverse differential uses one linear solve on the width graph, not 24 independent corrections.

In fact the absolute determinant of the 24-by-24 area Jacobian is

    (product_i w_i) det(X_I^T diag(h/w) X_I).

To see this, divide each row of the Jacobian by w_i. The two column blocks are D X_I and Y_B, with D=diag(h/w). Their 12-dimensional column spaces when D=I are orthogonal complements. The complementary maximal minors of X_I and Y_B therefore agree up to the signs of the Hodge star and an overall factor. That factor has absolute value one: both matrices have integer maximal minors in {0,+1,−1} by incidence total unimodularity, and both have full column rank. Laplace expansion over the first 12 columns now gives in absolute value Σ_S det(X_I[S])² ∏_{i∈S} D_ii, the Cauchy–Binet determinant above. Nonzero terms correspond exactly to spanning forests of the width graph with two components, one containing each terminal. A cycle gives dependent incidence rows; a component without terminal gives a constant null vector, and any forest rooted at both terminals gives determinant ±1 by leaf deletion. This is an exact determinant budget for the positive chart, regardless of which of the 24 sign chambers is used.
