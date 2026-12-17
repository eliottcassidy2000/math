# A plane bipolar contact graph gives the dual tiling, and its two axes split the area variation

This completes the geometric step left separate in [Euler’s one-axis log barrier](https://github.com/eliottcassidy2000/math/blob/08dc1a6b374aa87206ea9f9a083a55011923c55a/research/mondrian-positive-contact-diagram-log-barrier-and-stability.md), **when the labelled width graph is given with a plane embedding and its two terminals are cofacial**. The planar network method is in the tradition of [Brooks, Smith, Stone and Tutte](https://carlo-hamalainen.net/stuff/Brooks%2C%20Smith%2C%20Stone%2C%20Tutte%20-%20The%20dissection%20of%20rectangles%20into%20squares%20%281940%29.pdf). The new comparison here uses reciprocal widths from a weighted log barrier and gives an exact log-variation decomposition. It does not assign planarity to arbitrary abstract pairs of contact graphs, or guarantee rational lengths, distinct shapes, or absence of square tiles.

## Planar recovery and nonoverlap by bond slices

Let G be a finite plane DAG with source s, sink t, every vertex on an oriented s–t path, and s,t cofacial. Draw one extra exterior edge e_* from t back to s. Take positive width differences w_e=x_head−x_tail from x_s=0, x_t=W, and positive flows h_e conserving at every interior vertex. Close them into a circulation by sending the total flux H back on e_*. Discrete dual integration gives a face potential y with left-face height minus right-face height equal to h_e along each directed primal edge. For a short proof, a dual closed walk pairs with a primal cut; its signed flow is zero by conservation in the cut. Equivalently the elementary dual face cycles test divergence at primal vertices and generate all such cycles. Pin the right face of e_* to 0, so its left face is H.

For each original e use the rectangle
```
[x_tail(e),x_head(e)] × [y_right(e),y_left(e)].
```
At a regular abscissa x_0, the vertices with x<x_0 induce one connected set (follow oriented paths back to s), and those with x>x_0 induce one connected set (follow paths forward to t). Hence the edges between them, including e_*, form a bond. The planar dual of a bond is one simple cycle, with the two-edge multigraph case allowed. Traverse that cycle starting across the original edges from the right face of e_*; all ordinary edges cross the primal cut from the same side to the other, while e_* crosses back. On deleting the latter dual edge the remaining path runs monotonically from height 0 to H. The slice intervals of the displayed rectangles are exactly its consecutive intervals. They fill the whole vertical segment with disjoint interiors. Every original edge appears on some regular slice because it has positive width. Coverage at exceptional abscissae follows by closure, and any interior overlap would persist at a regular abscissa. Thus the recovered dual supplies actual nonoverlap and coverage, not only integrated area.

Consequently for **any** prescribed positive tile areas A_e, maximize Σ A_e log w_e on the pinned width potentials. The same strict concavity and boundary argument as Euler's gives a unique positive maximizer; stationarity gives h_e=A_e/w_e. The plane construction yields a tiling with height H=(Σ A_e)/W. If a second contact graph was specified in advance, require it to match the labelled face-dual of the chosen embedding after cutting the exterior edge (allowing prescribed identifications of equal-height faces if applicable). This extra discrete check cannot be replaced by a modular lift.

## Logarithmic Pythagoras for the two axes

Fix W and vary the positive A_e smoothly. The pinned Hessian is negative definite, so the optimum is smooth by the implicit function theorem. In edge coordinates put
```
z_e=d log A_e,      u_e=d log w_e,      v_e=d log h_e.
```
Product differentiation gives z=u+v. Let U be the relative-gradient subspace {(ξ_head−ξ_tail)/w_e : ξ_s=ξ_t=0}. Then u lies in U, and flow conservation gives v orthogonal to U in the weighted inner product Σ A_e p_e q_e: paired with any pinned ξ this is Σ (ξ_head−ξ_tail) d h_e=0. Thus u is the **orthogonal projection** of z onto U, and v is its complementary component. In particular
```
Σ A_e (d log A_e)² = Σ A_e (d log w_e)² + Σ A_e (d log h_e)².
```
This is an equality, not just a condition-number upper bound, and it keeps the actual marked edges on both axes. Uniform fractional scaling of all areas at fixed W moves heights only; changes in the gradient subspace go entirely into widths at first order. Comparing a real proposal with a dyadic rival still requires positivity; the identity does not lift congruence data into real geometry.

## Check of the published 24-tile contact incidence

The [coordinate sample](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md) gives one connected union of vertical contact intervals at each of 14 x-coordinates, and one connected union at each of 13 y-coordinates. Contract each vertical contact component to a vertex. Around it the outgoing tile edges occur bottom to top and incoming tile edges top to bottom. Add the exterior edge below the canvas. The following exact face-walk replay returns 13 dual faces; all 24 bottom/top pairs agree with their actual y contact labels.
```js
const V=[[0,768],[768,2048],[2048,16128],[2048,3456],[3456,16128],[3456,5040],[5040,16128],[5040,6888],[6888,14588],[14588,16128],[6888,12663],[12663,14588],[6888,11088],[11088,12663],[768,2688],[2688,9408],[9408,11088],[12663,16128],[2688,5376],[5376,7168],[7168,9408],[11088,16128],[0,5376],[7168,16128]];
const H=[[0,11550],[0,6930],[0,630],[630,6930],[630,1330],[1330,6930],[1330,2130],[2130,6930],[2130,3282],[2130,7890],[3282,4818],[3282,7890],[4818,6930],[4818,10450],[6930,11550],[6930,8250],[6930,12210],[7890,10450],[8250,11550],[8250,13200],[8250,12210],[10450,12210],[11550,13200],[12210,13200]];
const m=V.length,W=Math.max(...V.flat()),T=Math.max(...H.flat()),adj=new Map();
for(const x of new Set(V.flat()))adj.set(x,{left:[],right:[]});
for(const [i,[s,t]] of V.entries()){adj.get(s).right.push(2*i);adj.get(t).left.push(2*i+1);}
adj.get(W).right.push(2*m);adj.get(0).left.push(2*m+1);
const h2=e=>(e>>1)===m?-100:H[e>>1][0]+H[e>>1][1],rot=[];
for(const a of adj.values()){
 const Q=a.right.sort((u,v)=>h2(u)-h2(v)).concat(a.left.sort((u,v)=>h2(v)-h2(u)));
 for(let j=0;j<Q.length;j++)rot[Q[j]]=Q[(j+Q.length-1)%Q.length];
}
const faces=[],lab=[];
for(let d=0;d<2*(m+1);d++)if(lab[d]===undefined){let x=d,S=[];do{lab[x]=faces.length;S.push(x);x=rot[x^1];}while(x!==d);faces.push(S);}
const Y=faces.map(F=>[...new Set(F.map(d=>(d>>1)===m?(d&1?0:T):H[d>>1][1-(d&1)]))]);
if(Y.length!==13||Y.some(y=>y.length!==1)||!V.every((_,i)=>Y[lab[2*i+1]][0]===H[i][0]&&Y[lab[2*i]][0]===H[i][1]))throw Error("face labels");
```

Archive transfers: [the 24 tile real uniqueness pairing](https://github.com/eliottcassidy2000/math/commit/0dabc027391af371ba01495eeee50b0b845f9cd2) supplied the orthogonal primal/dual split, [rooted tournament edge recovery](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) keeps the orientation marks before comparing incidence, and [the sharp joint affine cube budget](https://github.com/eliottcassidy2000/math/commit/99bf424dd5b0107273824beba774caa3f24cccf2) illustrates the need for a genuine common coordinate chart. The planar bond argument is what promotes that local graph data to a geometric tiling here.
