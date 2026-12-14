# Integer pair prices reduce to one half-integral optimum's tight graph

The [weighted pair multicover decomposition](https://github.com/eliottcassidy2000/math/blob/657c645efdfe495ac6d9b413a0337b46818d4d07/research/gilbreath_weighted_pair_multicover_parity_and_vertex_cover_algebra_20261214.md) handles heterogeneous demands proportional to one multiplicity. There is an exact **coordinate-by-coordinate proximity rule** for arbitrary integer demands, including signed two-variable comparisons and affine offsets. It does not need a cover to have been obtained by scaling a base cover.

**Theorem.** Consider a finite real linear system of integer unary bounds and inequalities σ_i x_i+σ_j x_j≥d, with i≠j, σ_i,σ_j∈{−1,1}, d∈Z. Assume a bounded nonempty feasible polytope (the same proof applies when a finite optimum is attained at a vertex). Fix any half-integral LP minimizer z of a linear cost c·x; a minimizing vertex is always half-integral. If an integer feasible x is given, then its coordinatewise clip
```
y_i = min(ceil z_i, max(floor z_i, x_i))
```
is feasible and has cost no greater. If z is the unique LP minimum, then **every** integer optimum belongs to that box. In particular there is no need to search beyond one half-unit from the chosen half-integral LP minimum. This is an exact rounding problem on its tight signed graph.

## Why clipping respects both feasibility and objective

In the tight signed graph, propagating tight equations gives each coordinate as ± a component root plus an integer. A unary pin fixes that root integrally. Without a pin, an inconsistent sign around a cycle fixes twice the root integrally; if neither happens the whole component can perturb in opposite signed directions, so it is not part of a vertex. This explains the half-integer scale, including signed graphs not switchable to ordinary covers.

Clipping commutes with a sign if the signed coordinate is clipped to the bounds about its signed LP value. At a tight binary inequality, either both LP coordinates are integral or both signed coordinates are half-integral (the right side is integral). In the integral case the clipped sum equals the demand. In the half-integral case clipping fails only if both signed coordinates round down. Then the original integer x was already below the demand, impossible. If their clipped sum is demand+1, both signed coordinates rounded up, which requires the original signed sum to be at least demand+1. Thus at every tight row the displacement x−y has nonnegative signed row sum. Unary tight rows have the same one-coordinate property.

A nontight row stays satisfied anywhere inside the box: two integral coordinates cannot move, one half coordinate loses at most 1/2 against slack at least 1/2, and two half coordinates lose at most 1 against integral slack at least 1. Integer unary bounds are similarly unaffected. This proves clip feasibility. The displacement x−y can also be followed a sufficiently small positive distance from z in the *real* polytope: tight rows have the right sign and nontight rows have positive room. LP optimality forces c·(x−y)≥0 (strict if z is unique and x−y≠0). This proves both objective claims.

## Exact surcharge and affine demand offsets

Write x_i=floor z_i+b_i on the half-integral vertices, with b_i∈{0,1}; keep the other sites at z_i. Every tight signed pair becomes a single Boolean clause: with two plus signs it requires at least one bit equal to 1, with two minus signs at least one bit equal to 0, and with mixed signs it requires the positive bit to be at least the negative bit. Thus integer *feasibility* is exactly 2-SAT on the tight pairs, and integer *optimization* is exactly the weighted Boolean optimization on those clauses. The latter is not asserted to be polynomial time. For example x+y=1, x−y=0 gives a singleton half-integral LP and unsatisfiable rounding clauses. These are the signed systems of [Miné's octagon formulation](https://arxiv.org/abs/cs/0703084); in the unsigned unit-demand case the box reduction is the familiar [Nemhauser–Trotter persistency](https://doi.org/10.1007/BF01580444).

For ordinary weighted covers (+,+ constraints), let F be the half-integral sites and H the tight induced graph there, with isolated sites retained. The exact integer price is
```
LP_price + weighted_vertex_cover(H) − (1/2) Σ_{v ∈ F} c_v .
```
The residual cover is taken on the **tight** graph, not the whole graph induced on fractional sites. The difference matters as soon as slack constraints have different demands.

Now fix the graph and costs and let the right sides and unary bounds vary affinely with an integer multiplicity m, including fixed integer offsets. Assume nonempty bounded real polytopes for all sufficiently large m. Beyond a finite cutoff one LP vertex basis can be chosen that is optimal throughout: each basic solution is affine in m, feasibility changes only at the zeros of finitely many affine expressions, and comparisons of any two feasible basic costs become constant in sign. By the root propagation argument its coefficients are half-integers. For each parity of m, its fractional vertices and eventual tight rows are fixed, making the rounding clauses, feasibility and additive surcharge constant on that parity. If an integer feasible assignment exists in both classes, the exact price is eventually affine with the same slope and two constants. Multiplicative demands alone need no cutoff by the stronger layer-splitting result; affine offsets can require a cutoff. In the multi-parameter variant each stable optimal-basis chamber has constant rounding surcharge on its mod-2 residue classes.

**Archive and scope.** The [June conflict-graph/tournament bridge](https://github.com/eliottcassidy2000/math/blob/f189a7a66b168f06ab2b67156a740dde1ef7d891/01-canon/theorems/THM-520-alcuin-conflict-tournament-bridge-and-minor-monotonicity.md) translates the residual vertex-cover graph itself to ordered tournament arcs, not the original demand-labelled cover. The [marked shore quotient](https://github.com/eliottcassidy2000/math/blob/b15b3a9b350783d57f96908f079d18bee3db3704/research/hadamard_shore_catalan_dyadic_smith_support_20261214.md) has a different global mass constraint; it may break this two-variable LP form, so none of these proximity claims apply to that extra row or imply unrestricted #600. For periodic sampling with a varying phase graph, the finite-chamber theorem requires a fixed quotient; no passage to arbitrary periods is claimed.

**Replay.** Exact half-grid and integer enumeration checked 360 small signed systems, 7,221 feasible candidate clips, and optimal prices. The infeasible equality example is proved directly above.

```js
let tests=0,clipped=0,infeasible=0,seed=99;
const rnd=m=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return(seed>>>11)%m;};
for(let t=0;t<360;t++){
 const n=2+t%4, A=[],c=Array.from({length:n},()=>rnd(9)-4);
 const ref=Array.from({length:n},()=>rnd(7)-2);
 for(let j=0;j<3*n;j++){
  let a=rnd(n),b=rnd(n-1);if(b>=a)b++;
  const u=rnd(2)?1:-1,v=rnd(2)?1:-1;
  const d=Math.floor((u*ref[a]+v*ref[b])/2)-rnd(3);
  A.push([a,b,u,v,d]);
 }
 const feasible=x=>A.every(([a,b,u,v,d])=>u*x[a]+v*x[b]>=2*d);
 const cost=x=>x.reduce((a,x,i)=>a+c[i]*x,0);
 let Z=null,cp=Infinity;
 for(let j=0;j<7**n;j++){
  const x=Array.from({length:n},(_,i)=>(Math.floor(j/7**i)%7)-2);
  const d=cost(x);if(feasible(x)&&d<cp){cp=d;Z=x;}
 }
 if(!Z)throw Error('planted feasibility');
 const lo=Z.map(x=>2*Math.floor(x/2)),hi=Z.map(x=>2*Math.ceil(x/2));
 const I=Z.map((z,i)=>i).filter(i=>Z[i]%2!==0),T=A.filter(([a,b,u,v,d])=>u*Z[a]+v*Z[b]===2*d);
 let ci=Infinity,cr=Infinity;
 for(let j=0;j<4**n;j++){
  const x=Array.from({length:n},(_,i)=>2*((Math.floor(j/4**i)%4)-1));
  if(!feasible(x))continue;ci=Math.min(ci,cost(x));
  const y=x.map((x,i)=>Math.max(lo[i],Math.min(hi[i],x)));
  if(!feasible(y)||cost(y)>cost(x))throw Error('clip');clipped++;
 }
 for(let j=0;j<2**I.length;j++){
  const x=lo.slice();I.forEach((a,i)=>{if(j>>i&1)x[a]=hi[a]});
  const passes=T.every(([a,b,u,v,d])=>u*x[a]+v*x[b]>=2*d);
  if(passes!==feasible(x))throw Error('clause');
  if(passes)cr=Math.min(cr,cost(x));
 }
 if(ci!==cr)throw Error('optimum');tests++;if(ci===Infinity)infeasible++;
}
console.log({tests,clipped,infeasible});
```
