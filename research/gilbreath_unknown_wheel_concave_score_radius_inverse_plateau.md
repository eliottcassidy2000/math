# First wheel radius for one concave score, without a width bound

[Euler's proximity cut](https://github.com/eliottcassidy2000/abstract-structures/blob/87f6ac5db8732456c729b9618021533d113c88bb/cards/marked-ray-escape/gilbreath-wheel-mixed-objective-proximity-cut.md) maximizes one mixed linear score with unknown prefix residues at a given radius. [Hadamard's sharp proximity theorem](https://github.com/eliottcassidy2000/math/blob/839bd05a2b9b1e8ca8ca2e427c8dd90ba6bc89d5/research/gilbreath_sharp_concave_proximity_for_crossing_wheel_20261214.md) does the same for separable concave scores. The fixed-radius oracle can be inverted in a short exact window, even for arbitrary crossing constraints and separable piecewise-linear concave scores. The new step is a **slope-or-plateau dichotomy**, not a bound on an exact interior hit.

## Model and explicit window

Fix one set of allowed wheel residues at each rooted prefix. Take a fixed radius phase a and write k=Wq+a. The unmarked real domain is a bounded difference-constraint polytope P(q), whose right sides are constants or constants plus Wq. Let f(z)=Σ f_i(z_i), each given by finitely many concave linear pieces with integer slopes and integral breakpoints. Integer-valued linear scores on differences are included. Set

    H=(n−1)(W−1),  J=Σ_i Lip(f_i),  D=JH,

where n counts the anchor. For a linear score Σ b_i z_i with Σ b_i=0, use the sharper D=BH with B=Σ_(b_i>0)b_i. Let q_L be the larger of the first block with a wheel-feasible point (no quota) and the first integer block meeting the score quota T in the unmarked real relaxation. The former uses the [unfixed phase reachability lift](https://github.com/eliottcassidy2000/math/blob/e3ba64365ea2f3857bbfe6d7c89c478535cb7b47/research/gilbreath_wheel_unfixed_phase_cycle_lift_20261214.md); the latter is one LP using the score's hypograph. If either has no solution the original problem has none.

If a marked point ever reaches f≥T, one does by

    q_U = q_L + ceil(D/W) + 1 + ceil(H/W).

A binary search in this window with the proximity min-cut oracle gives the exact first block, or certifies failure at every radius. For top phase a=W−1 this chooses the first physical radius block; a final monotone phase search refines it. The number of fixed-radius calls depends logarithmically on the displayed window length, not on the numerical gaps or radius. For usual unit signed driver margins B≤r. The concave theorem computes a one-sided maximum, not membership in a potentially gapped attainable-score set; [the exact lower quota for linear scores](https://github.com/eliottcassidy2000/abstract-structures/blob/a416f6bec4ed61f6aa60c71109b8478e49ee9fea/cards/marked-ray-escape/gilbreath-wheel-one-sided-radius-proximity.md) also has a direct exchange proof, and [the exact-hit decoder](https://github.com/eliottcassidy2000/math/blob/4dbed60ae4e4fe8900fe1c94cdffffc7567b3c52/research/gilbreath_crossing_exact_margin_proximity_by_gap_compression_20261214.md) solves a different problem on bounded-width systems.

## Why the window works

At an integer q the unmarked optimum may be chosen integral: shared-phase rounding preserves the difference constraints, and f is affine between successive integers in each coordinate, so the rounded score averages to the real one. In the sharp proximity proof, choose a closest wheel maximizer y to this integer x. Every consecutive gap between sorted deviations y_i−x_i is <W: a gap on either side of the anchored zero can be compressed by the W-exchange without hurting the score. Hence the **spread** of the deviations, not just their individual absolute values, is at most H. In particular the score loss is at most D by Lipschitz continuity (or by the positive mass times the spread in the linear case). And every difference z_v−z_u changes by at most H.

Now let R(q)=max_(z in P(q)) f(z) for real q. It is concave, nondecreasing, and piecewise affine. Every positive slope is **at least W**. To see quantization, restrict temporarily to a Cartesian cell of the score's coordinate breakpoints. On that cell the objective is linear with integer coefficients and the cell walls are extra fixed difference bounds to the anchor. The optimal value when feasible is a min-cost transshipment value; an integral dual flow gives an affine line whose slope is a multiple of W. One may remove cycles since their costs are nonnegative at feasible q, leaving finitely many relevant integral flows. Each cell value is piecewise affine with those slopes. Taking the maximum across finitely many cells cannot introduce another slope. Global concavity follows independently by taking convex combinations of feasible potentials and using concavity of f. This rules out a spurious recovery of growth after a flat segment.

Put q_1=q_L+ceil(D/W)+1. If R is still growing after q_1, it has grown by more than D since q_L; the marked optimum at q_1 then reaches T by the proximity loss bound. Otherwise R is flat from q_1 onward. Freeze an integer unmarked optimum x at q_1: it stays optimal at all larger q. If a marked point ever reaches T later, take a closest optimal marked point y at that later radius. Its differences are within H of x's differences, hence y already satisfies the radius edges at q_1+ceil(H/W). The hard edges and residue domains are unchanged. This proves the same score is available by q_U. Neither branch assumes a fixed wheel word or bounded treewidth.

Archive transfers: the [Petersen pentagon/pentagram notebook](https://github.com/eliottcassidy2000/math/blob/63c2393c477079a2888ee62fe10928ef43b5e6ee/04-computation/double_five_pentagon.py) suggested identifying two complementary modes instead of forcing one regime; the [cohomological three-distance work](https://github.com/eliottcassidy2000/math/blob/43fd12d899bd650c2a2a77b9e6e2600d33190382/07-reflections/cohomological-three-distance-complementarity-and-the-sqrt21-bridge-is-the-certification-residual-kps.md) suggested distinguishing an empty feasible region from a closed threshold plateau; and the [Beatty–Pell crossover ledger](https://github.com/eliottcassidy2000/math/blob/57d1d8e6b6ef1501bc5a09d23d9e41095c846e8a/07-reflections/beatty-pell-crossover-word-and-lrc-address-ledgers.md) suggested keeping the discrete address and additive slack as different coordinates. These are proof-design seeds only.

Replay: 800 exact bounded crossing-chart examples (400 linear, 400 clipped concave), including 3,836 checks of sharp spread proximity and the resulting objective loss. The hard box in the replay is part of the model, not a truncation assertion. No consecutive-prime realization or Gilbreath-wall claim follows.

```js
let seed=1823,checked=0,prox=0,interesting=0,nonlinear=0;const rand=m=>(((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>7)%m);
const ceil=(n,d)=>Math.ceil(n/d);
const mod=(x,W)=>(x%W+W)%W;
for(let tr=0;tr<800;tr++){
 const n=3+rand(2),W=2+rand(4),a=W-1,d=Array.from({length:n-1},()=>3+rand(7));
 const sig=d.map(()=>rand(2)?1:-1),m=d.length,b=Array(n).fill(0);
 for(let j=0;j<m;j++){b[j]-=sig[j];b[j+1]+=sig[j];}
 const penalty=tr&1?b.map(()=>rand(3)):b.map(()=>0), C=b.map(()=>rand(9)-4); const B=tr&1?b.reduce((x,y,j)=>x+Math.abs(y)+penalty[j],0):b.reduce((x,y)=>x+Math.max(y,0),0),T=rand(16)-14,H=(n-1)*(W-1);
 const A=[[0],...d.map(()=>Array.from({length:W},(_,i)=>i).filter(()=>rand(4)))],E=[];
 for(let j=0;j<3;j++){const u=rand(n),v=rand(n);E.push([u,v,rand(15)-4]);}
 const P=[],x=[0];
 function rec(i){
  if(i===n){
   if(!E.every(([u,v,c])=>x[v]-x[u]<=c))return;
   const g=d.map((_,j)=>x[j+1]-x[j]),k=Math.max(...g.map(Math.abs));
   if(g.some((z,j)=>d[j]+z<1))return;
   const val=x.reduce((t,z,j)=>t+z*b[j]-penalty[j]*Math.abs(z-C[j]),0),wheel=x.every((z,j)=>A[j].includes(mod(z,W)));
   P.push({v:x.slice(),q:Math.max(0,ceil(k-a,W)),val,wheel});return;
  }
  for(let j=-8;j<=8;j++){x[i]=j;rec(i+1);}
 }rec(1);
 let F=Infinity,R=Infinity,M=Infinity;
 for(const y of P){if(y.wheel)F=Math.min(F,y.q);if(y.val>=T)R=Math.min(R,y.q);if(y.wheel&&y.val>=T)M=Math.min(M,y.q);}
 if(F<Infinity&&R<Infinity){
   const L=Math.max(F,R),Q=L+ceil(B*H,W)+1+ceil(H,W);
   if(M<Infinity&&M>Q)throw Error("radius window");
   if(M> L && M< Infinity)interesting++;
 }
 for(let q=0;q<=6;q++){
   const U=P.filter(y=>y.q<=q),Y=U.filter(y=>y.wheel);
   if(!Y.length)continue;
   const X=U.reduce((x,y)=>y.val>x.val?y:x),Z=Math.max(...Y.map(y=>y.val));
   if(!Y.some(y=>{if(y.val!==Z)return false;let d=y.v.map((v,i)=>v-X.v[i]).sort((a,b)=>a-b);return d.every((u,i)=>!i||u-d[i-1]<W);}))throw Error("range proximity");
   if(X.val-Z>B*H)throw Error("value proximity");prox++;
 }
 checked++;nonlinear+=(tr&1);
}
if(checked!==800||prox!==3836||nonlinear!==400)throw Error('census');console.log({checked,prox,interesting,nonlinear});
```
