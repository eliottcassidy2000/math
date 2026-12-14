# Sharp proximity and minimization for concave scores on relative heights

[Hadamard's proximity theorem](https://github.com/eliottcassidy2000/math/blob/839bd05a2b9b1e8ca8ca2e427c8dd90ba6bc89d5/research/gilbreath_sharp_concave_proximity_for_crossing_wheel_20261214.md) handles concave scores on individual prefix heights. It extends to any sum of discrete-concave readouts of **differences** of two prefix heights, including soft penalties on any gap or any overlapping span. Pairwise terms are no longer unary, but the residual threshold network still needs only one cut. This is an arithmetic fixed-radius result, not a proof of consecutive-prime realization or the wall bound.

## Setup and sharp exchange

Let P be a bounded integral difference system, rooted at height zero on n vertices, with prescribed sets of allowable residues mod W per vertex for a common missed class. Use the score F(x)=Σ_e f_e(x_v−x_u), where each f_e has nonincreasing discrete increments. The score graph can differ from the constraints graph. Unary scores are terms with the root.

For any unmarked integral optimum x and any optimum y in a feasible residue word, order d_i=y_i−x_i, including zero at the root. For an adjacent gap at least W take the side away from zero and move that side of y toward x by W and of x toward y by W. On each crossing edge the two readouts (a,b) move to (a+W,b−W) after orienting them in increasing order. The new values lie between a and b because their separation is at least W. Each of x and y therefore remains feasible, and the y phase is unchanged. For the concave extension on the readout of that edge,
`f(a+W)+f(b-W) >= f(a)+f(b)`,
regardless of which of x and y owned the lower value. Sum over all edges, including noncrossing ones (unchanged). Neither score can increase, by their respective optimality, so both are preserved. Repeating the exchange on y alone with x kept as the original center gives a closest optimum within (n−1)(W−1) of x. The bound stays sharp by the monotone path with a unary loss.

For explicit concave piecewise-linear costs with integer breakpoints, the unmarked optimum is obtainable by an LP maximizing the sum of hypograph variables. An optimal real solution may be rounded by a common phase floor(x_i+θ). That leaves every integral difference bound intact. The difference on each edge is either floor or ceil of the original real difference, with expected value the original difference. The expected rounded cost is therefore the linearly interpolated cost, even though the edge readouts are dependent. Sweeping at the fractional-coordinate breakpoints finds an integer unmarked optimum.

## One weighted cut in the common window

At vertex u list its admissible labels a_0<a_1<... in that window, and at v list b_0<b_1<.... Use threshold variables U_i=[x_u>=a_i] and V_j=[x_v>=b_j]. All hard difference constraints become implications between thresholds, including bottom levels forced active and boundary levels forced inactive. For a score edge, let G(i,j)=−f(b_j−a_i) be its convex loss. The adjacent mixed difference
`delta_ij = G(i,j)-G(i-1,j)-G(i,j-1)+G(i-1,j-1)`
is nonpositive: increasing a shifts the increment of the convex loss over the b-step to the left. This is true for irregular label spacings, not only consecutive integers. Telescoping writes G as a constant, unary threshold terms, and Σ delta_ij U_i V_j. With lambda=−delta_ij, each such term is the cut arc cost lambda U_i(1−V_j), minus the unary lambda U_i. All finite arc capacities can be made nonnegative by the usual source/sink encoding of signed unary costs and constants. Implications enforce threshold nesting and feasibility. Thus a single minimum cut optimizes F. With L=1+2(n−1)(W−1), the graph has O(nL) vertices and O(e_score L²+e_constraints L+nL) arcs. The window and graph sizes do not depend on the physical span or radius magnitude.

## Which signs admit this method?

The same proof applies to a signed interaction graph whenever flipping selected vertex coordinates makes **every** soft interaction and hard two-vertex constraint a difference (the wheel sets are reflected along with coordinates). Equivalently the required relative switches are consistent around each signed cycle. Unbalanced does not mean every instance is hard, but unrestricted soft sums admit a crisp obstruction even without wheel or crossing locks. For binary x_i in [0,1], maximize
`sum_i x_i − sum_{ij in E} max(0,x_i+x_j−1)`.
Each pair reward is concave as a function of its sum. The optimum is alpha(G): a selected set S has score |S|−|E(S)|, and deleting one endpoint of each internal edge leaves an independent set of at least that size. An independent set itself has zero penalty. Thus a general soft-sum extension would also solve maximum independent set. This does not assert hardness for signs coming from a genuine scalar fold, which may obey extra restrictions. In the wheel setting, the useful special case is a joint score on physical gap and interval discrepancies, not independent optimization of two exact margins.

## Two-probe first-radius extension for one lower threshold

[Hadamard's plateau inverse](https://github.com/eliottcassidy2000/math/blob/36eeb53590ac1696066759e7d7de65b23eda1b08/research/gilbreath_unknown_wheel_concave_score_radius_inverse_plateau.md) is for unary scores. The edge-difference theorem also gives a direct inverse with just one *unmarked score probe* after the first LP. For this inverse assume integer-valued explicitly piecewise-linear scores with integer breakpoints and integer slopes, and let K_e bound the absolute slopes of edge e. Set D=(n−1)(W−1) and L=D Σ_e K_e. In the exchanges the whole deviation spread, not just distance to the root, is at most D, so each edge read loses at most K_e D.

Given integer threshold T, solve the real LP minimizing the radius subject to the score being >=T, before applying the wheel; round its radius up to integer k0. This is the first unmarked integer radius, by common rounding of the score at an integral radius. Write V(k) for the unmarked optimum. It is nondecreasing and concave in real k by convex mixing, and integer at integer k by the common-phase rounding proof.

Probe at a=k0+L. If V(a)>=T+L, freeze an integral unmarked optimum x at a. If any wheel witness is ever feasible, then at some radius >=a its word is feasible. Apply the sharp chart theorem there with **zero objective** and unmarked x. The resulting marked point has deviation spread at most D, so it meets the true score threshold and all driver edit bounds at radius a+D. If instead V(a)<T+L, then not all L successive integer increments from k0 to a can be positive. One increment is zero, hence V is constant from a onward by concavity and monotonicity. The optimum x at a is now optimum at every later radius. Apply the true objective proximity theorem to any eventual qualifying marked point (extend its radius to at least a first). The compressed point still qualifies and obeys radius a+D. For L=0 only the first case is needed.

Consequently a **single exact fixed-radius min-cut at a+D tests existence forever**, and when feasible a binary search within [k0,a+D] finds the first radius. The search needs O(log(2+L+D)) cuts, independent of the absolute target radius and of the original gap sizes. The threshold is one-sided; this does not fill exact interior holes or optimize several independent scores. The bound applies also after any consistent sign switching that turns all readouts into differences.

## Replay

The replay exhausts 960 small boxes with concave edge scores and verifies the mixed-difference expansion on irregular label banks. Another 256 wider flat-region fixtures execute 12,805 actual residue-preserving cut shifts. The proof, not the finite tests, gives the sharp proximity and min-cut completeness.

```js
let seed=203019;
const R=n=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n);
const mod=(x,W)=>(x%W+W)%W;
let feasible=0,steps=0,monge=0;
for(let t=0;t<960;t++){
 const n=3+R(2),W=2+R(4),B=5+R(3),edges=[],terms=[];
 const anchor=[0,...Array.from({length:n-1},()=>R(2*B+1)-B)];
 const allowed=anchor.map(x=>new Set([mod(x,W),...Array.from({length:W},(_,i)=>i).filter(()=>R(2))]));
 for(let i=0;i<2*n+1;i++){
   const u=R(n),v=R(n);if(u===v)continue;
   if(R(2))edges.push([u,v,anchor[v]-anchor[u]+R(6)]);
   const m=R(11)-5,l=R(7)-3,b=1+R(4);
   terms.push({u,v,f:x=>l*x-b*Math.abs(x-m)});
 }
 const ok=a=>edges.every(([u,v,k])=>a[v]-a[u]<=k)&&a.every(h=>Math.abs(h)<=B);
 const val=a=>terms.reduce((s,{u,v,f})=>s+f(a[v]-a[u]),0);
 let X,Y,ax=-Infinity,ay=-Infinity,marked=[];
 function go(a){
  if(a.length<n){for(let j=-B;j<=B;j++)go([...a,j]);return;}
  if(!ok(a))return;const z=val(a);
  if(z>ax){ax=z;X=a;}
  if(!a.every((v,i)=>allowed[i].has(mod(v,W))))return;
  marked.push(a);
  if(z>ay){ay=z;Y=a;}
 }go([0]);
 if(!Y)throw Error("anchor");
 feasible++;
 for(;;){
  const d=[...new Set(Y.map((v,i)=>v-X[i]))].sort((a,b)=>a-b);
  let i=1;while(i<d.length&&d[i]-d[i-1]<W)i++;
  if(i===d.length)break;
  const side=Y.map((v,j)=>d[i]>0?v-X[j]>=d[i]:v-X[j]<=d[i-1]),delta=d[i]>0?-W:W;
  const y=Y.map((v,i)=>v+delta*(+side[i])),x=X.map((v,i)=>v-delta*(+side[i]));
  if(!ok(y)||!ok(x)||val(y)+val(x)<ay+ax||val(y)!==ay||y[0]!==0)throw Error("cut");
  Y=y;steps++;
 }
 if(Y.some((v,i)=>Math.abs(v-X[i])>(n-1)*(W-1)))throw Error("proximity");
 const L=allowed.map((a,i)=>i===0?[0]:Array.from({length:2*B+1},(_,j)=>j-B).filter(j=>a.has(mod(j,W))));
 for(const {u,v,f} of terms){
   const A=L[u],B=L[v],G=(i,j)=>-f(B[j]-A[i]);
   const D=(i,j)=>G(i,j)-G(i-1,j)-G(i,j-1)+G(i-1,j-1);
   for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++){
     let z=G(i,0)+G(0,j)-G(0,0);
     for(let a=1;a<=i;a++)for(let b=1;b<=j;b++){
       const v=D(a,b);if(v>0)throw Error("Monge");z+=v;monge++;
     }
     if(z!==G(i,j))throw Error("cut expansion");
   }
 }
}
console.log({feasible,steps,monge});
let stressMoves=0;
for(let t=0;t<256;t++){
 const n=3+R(4),W=2+R(8),L=40+R(300),x=Array(n).fill(0);
 let y=[0,...Array.from({length:n-1},()=>R(2*L+1)-L)];
 const val=z=>-z.flatMap(a=>z.map(b=>Math.max(0,Math.abs(b-a)-2*L))).reduce((a,b)=>a+b,0);
 for(;;){
  const d=[...new Set(y)].sort((a,b)=>a-b);
  let i=1;while(i<d.length&&d[i]-d[i-1]<W)i++;
  if(i===d.length)break;
  const pos=d[i]>0,old=y;
  y=y.map(a=>a+((pos?a>=d[i]:a<=d[i-1])?(pos?-W:W):0));
  if(val(y)!==val(x)||y[0]!==0||y.some((a,i)=>mod(a-old[i],W)!==0))throw Error("stress");
  stressMoves++;
 }
 if(y.some(a=>Math.abs(a)>(n-1)*(W-1)))throw Error("stress proximity");
}
console.log({stressMoves});
```
