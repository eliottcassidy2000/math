# Few heavy tight classes suffice for an exact wheel inverse

The [unit-charge rail criterion](https://github.com/eliottcassidy2000/math/blob/8431b9656cc319639663f5781788d5a931c3b223/research/gilbreath_unknown_phase_exact_margin_threshold_charges_20261214.md) fills in the exact margins between two extrema when all surviving charges are ±g. This extends it to **a fixed number of exceptional charges, with arbitrary quotient width and unknown wheel phases**. The heavy values need not be enumerated across their numerical ranges. We price one exact score.

## Pinning cannot create a new free tight class merger

Start with a feasible system of integral difference constraints and an anchor x_0=0. Contract all intrinsic zero-cycle classes with their forced offsets. The coefficient of each surviving class is the sum of the original score coefficients on that class. Call a free class light if its charge is 0 or ±g, for some positive integer g, and heavy otherwise.

Pin any chosen heavy classes to feasible **integer** values. Add two difference edges to the common anchor for each pin. A new zero-weight cycle that merges old classes must contain a new edge; it therefore contains the anchor. Thus any newly merged class is itself fixed. In particular, **no free light charges can be added together merely by imposing the pins**. This works when the pin is on the boundary of its feasible interval and forces many further classes. Those additional classes are attached to the anchor, not to one another in the free quotient.

After pins, the remaining scaled light score has coefficients 0 or ±1 on every free class. Its attainable values fill its integer range, by the single-class step argument for integral difference constraints. Constants from additional pinned classes are integers in these units. The score endpoints are integral because the difference system is integral. To construct a witness without walking across huge heights, interpolate between integral extremizers, then sweep the common rounding phase. Resolve tied unit jumps in a topological order of tight incoming edges after contracting the pinned zero cycles. A single free-class increment changes the light score by at most one, and averaged rounded scores straddle the target, so this sweep hits its exact value.

## Mixed-integer reduction with only exceptional coordinates integral

On the [unknown-phase threshold graph](https://github.com/eliottcassidy2000/math/blob/12ad8b521aa335e99dcf877d963a5486ee43fa7a/research/gilbreath_unknown_wheel_phases_threshold_lift_overlapping_spans_20261214.md) for a fixed common missed-residue tuple, keep all graph constraints but require only the k heavy class coordinates to be integers. Also enforce that the light score in units of g is an integer: introduce a variable m and set

    scaled light score = m,     fixed offset + heavy score + g*m = target.

When g=1 that auxiliary integrality is automatic, so only k coordinates need integer restrictions. Any genuine integer solution solves this mixed system. Conversely a mixed solution supplies integer pins and a real feasible light score m; the light-rail theorem after pinning lifts it to a genuine integer potential, hence to one wheel-legal perturbation. There is no separate phase-word enumeration. [Lenstra's mixed-integer result, Section 5](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf#page=11), gives polynomial bit complexity when the number of integer variables is fixed. A numerical wheel factor remains because the lift has W thresholds per prefix.

## First radius in each residue phase

At fixed radius remainder a, put k_radius=Wq+a with q a nonnegative integer. As in the [parallel-edge cycle inverse](https://github.com/eliottcassidy2000/math/blob/b11dcc4fd75cdeb19afdb33848961752f63fab3c/research/gilbreath_overlapping_wheel_spans_cycle_inverse_20261214.md), keep positivity and the lower radius bound as separate edges. Lifted difference-edge weights are affine in q with nonnegative slopes. Let q_0 be the first feasible block ignoring the exact score; it comes from the base network. Deal with q_0 separately. For q>=q_0+1 the intrinsic zero-cycle classes and their offsets are **constant**: any positive-slope zero cycle would have been negative at q_0 and contradicted feasibility there; all surviving zero cycles consist entirely of constant edges. This remains true when the wheel class has holes.

Compute the classes at q_0+1, keep q itself as one more integer variable in the mixed formulation, and minimize it under q>=q_0+1. Given any mixed solution, its q is integral, so all claims about feasible pinning and lifting apply to that radius. Combining the special first block and the stable regime gives the exact first radius in that residue phase. Repeating over the numerical W remainders and common missed tuples is exact and polynomial when the heavy count is bounded on the strata being searched, with **no scan of the radius or heavy heights**. A low heavy count only in the top phase does not by itself control the other radius remainders. Unlike the general exact-margin hardness examples, the guarantee here is specifically for few nonunit free-class charges.

Three atlas moves: [marked integral lattices](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/marked-integral-lattice) isolates the exceptions before relaxing coordinates; [fixed-fiber ledgers](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) assigns one true heavy tuple to both readouts; [missed interactions](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/hidden-mixed-direction) identifies a newly tight merge as the potential source of holes and shows that pinning can trigger it only at the anchor. This is wheel admissibility, not consecutive-prime realization.

## Exact small replay

The following independently tests 4,938 integral heavy fibers in small bounded difference graphs. It checks interval filling of the light score, and all 23,417 newly merged vertex pairs in these fibers are anchored. It tests the pinning/rail lemma, not a numerical implementation of Lenstra's algorithm.

```js
function components(n,E,x){
 const b=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i===j));
 for(const [u,v,w] of E)if(x[v]-x[u]===w)b[u][v]=true;
 for(let j=0;j<n;j++)for(let i=0;i<n;i++)if(b[i][j])for(let k=0;k<n;k++)b[i][k]||=b[j][k];
 return b.map((r,i)=>r.findIndex((s,j)=>s&&b[j][i]));
}
function exactPoints(n,E){
 const out=[],x=[0];
 function go(i){
  if(i===n){out.push(x.slice());return;}
  for(let a=-2;a<=2;a++){x[i]=a;if(E.every(([u,v,w])=>Math.max(u,v)>i||x[v]-x[u]<=w))go(i+1);}
 }
 go(1);return out;
}
let seed=2003,groups=0,mergers=0;
const R=m=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>11)%m;
for(let t=0;t<1100;t++){
 const n=3+R(4),E=[],x=Array.from({length:n},(_,i)=>i?R(5)-2:0);
 for(let i=1;i<n;i++)E.push([0,i,2],[i,0,2]);
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)if(i!==j&&R(3))E.push([i,j,x[j]-x[i]+R(4)]);
 const B=components(n,E,x), C=[...new Set(B)].slice(1),heavy=C.filter(()=>R(3)===0),light=C.filter(j=>!heavy.includes(j));
 const sign=light.map(()=>R(2)?1:-1),G=new Map();
 for(const y of exactPoints(n,E)){
  const k=heavy.map(j=>y[j]).join(",");
  if(!G.has(k))G.set(k,{ex:y,score:new Set()});
  G.get(k).score.add(light.reduce((a,j,i)=>a+y[j]*sign[i],0));
 }
 for(const {ex:y,score} of G.values()){
  const pinned=E.concat(heavy.flatMap(j=>[[0,j,y[j]],[j,0,-y[j]]]));
  const C=components(n,pinned,y);
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(B[i]!==B[j]&&C[i]===C[j]){
   if(C[i]!==C[0])throw Error("unanchored merger");mergers++;
  }
  if(Math.max(...score)-Math.min(...score)+1!==score.size)throw Error("hole");
  groups++;
 }
}

if(groups!==4938||mergers!==23417)throw Error("replay totals");
```
