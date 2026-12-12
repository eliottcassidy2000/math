# SAT witness projections admit approximate sections, but exactness has a quantitative cost

Let Y be the cubical solution complex of a non-tautological CNF and X its filled literal-witness complex as in [Gauss's construction](https://github.com/eliottcassidy2000/math/commit/c547d63e66415bdee86c82a02aa00a660595c00a). At y∈Y each clause has a witness probability simplex on its literals true throughout the smallest cube containing y. Write p:X→Y for the projection. The base metric is coordinate ℓ∞; for witness tuples use the maximum of the total-variation distances across clauses. Give X the maximum of base and witness metrics. We call a map s:Y→X an ε-section if ‖ps(y)−y‖∞≤ε everywhere. This does not mean ps=id.

Every instance has an explicit ε-section for any 0<ε<1/2, with witness Lipschitz constant at most 4/(3ε) in width three, or 1/ε in width two. Both inverse homotopies can move the base by at most ε. If an exact continuous section fails, however, the Lipschitz constant of *every* ε-section diverges at least as 1/(2ε) in width three. For width two the worst constant is exactly 1/ε, attained already by x∨y. As a consequence, a finite-tolerance gap problem remains coNP-hard.

## 1. Round the position, spread the witness

Define a scalar cε on [0,1]: it is 0 on [0,ε], 1 on [1−ε,1], and linear in between. Let c act on every coordinate. It preserves every cube setwise, fixes each Boolean vertex, and satisfies ‖c(y)−y‖∞≤ε.

For a literal ℓ in a clause C, let d_ℓ(y) be the distance of its variable coordinate from the satisfying endpoint of ℓ. Define f_ℓ=max(0,1−d_ℓ/ε) and project the vector f to the probability simplex in Euclidean norm. Equivalently, set

    w_ℓ=max(f_ℓ−λ,0),   with Σw_ℓ=1.

At least one literal in C is true on the cube of y, so max f=1, and λ≥0. Thus every positive w_ℓ has d_ℓ<ε, making that literal true at c(y). The pair (c(y),w(y)) lies in X. There is no need to solve satisfiability or enumerate the faces to evaluate this map on a point of Y; it uses coordinate rounding and a sort in each clause.

On a region where the simplex projection has active support of size j, the derivative on that support subtracts the mean: D_i=g_i−(Σ_active g)/j, and it is zero elsewhere. The operator norm from ℓ∞ to total variation is

    max_(0≤a≤j) 2a(j−a)/j = 2 floor(j²/4)/j.

Indeed half the ℓ1 norm of a zero-sum vector is the largest sum over any subset. For an a-element subset, the linear functional has coefficient 1−a/j on the subset and −a/j on its complement in the active support. The simplex projection is continuous and piecewise affine; summing this bound along a straight segment proves a global bound even when the active set changes. Composing with f yields the stated witness constants. The base coordinate has Lipschitz constant 1/(1−2ε), which must also be included for the full product metric (and is at most 1/ε when ε≤1/3).

The straight segment y→c(y) is in the cube of y and never moves more than ε. For (y,w)∈X, first move y along this segment keeping w, allowed because the segment retains all originally fixed coordinates of y. At c(y), linearly interpolate from w to the canonical w(y) inside the convex witness fiber there. This is a homotopy in X from the identity to sp, with base motion at most ε. It is not a fiberwise deformation retraction over the identity: the base rounding is the escape from the exact-section obstruction.

## 2. Forced steepness at a failed vertex

Use the failed-vertex characterization from [Kaczynski's exact section theorem](https://github.com/eliottcassidy2000/math/commit/6b731fc8af2837588911a7db9329b41b402bdebd). At some satisfying vertex v, a clause has k true literals, every one of which has a legal flip. Necessarily k≥2, since the sole true literal of a clause could not have a legal flip.

Choose δ with ε<δ<1−ε. For each of the k literals ℓ consider y_ℓ at distance δ from v on the incident edge where ℓ switches off. Then ‖y_ℓ−y_m‖∞=δ for ℓ≠m. An ε-section's image at y_ℓ cannot give ℓ any mass because the satisfying endpoint of its coordinate is further than ε away. It cannot give an originally false literal any mass either, since the clause is non-tautological and all those coordinates remain at their original endpoints. So its witness distribution w_ℓ is supported on the other k−1 true literals of the clause.

Any one such distribution w_ℓ puts mass at least 1/(k−1) on some label m≠ℓ. But w_m puts zero on m. Thus their TV distance is ≥1/(k−1). Letting δ decrease to ε forces a witness Lipschitz constant ≥1/[(k−1)ε]. For x∨y at vertex 11 this is exactly 1/ε, matching the binary construction's witness bound. This argument is local and does not require the projection of an approximate section to stay in a particular base cube.

Conversely, if an exact section exists, choose stable witnesses at Boolean vertices and extend them by multilinear interpolation, as in the exact criterion. Equivalently, sample independent Bernoulli coordinates of means y_i, and take the distribution of the witnesses chosen at the sampled vertex. That vertex almost surely belongs to the minimal cube of y. A coordinatewise maximal coupling for y,z changes some sampled bit with probability at most Σ|y_i−z_i|. Therefore the exact section has witness Lipschitz constant at most n in n variables, globally in ℓ∞, and full product constant at most n for n≥1.

In particular at ε=1/(8n) the guaranteed-satisfiable 3-CNF family in Kaczynski's reduction has the promise gap: in the exact yes case there is an ε-section with full Lipschitz constant ≤n, and in the no case every ε-section needs constant ≥4n. Deciding which side holds is coNP-hard by the same reduction. This does not assert membership in coNP for a general tolerance-and-constant decision problem. It distinguishes construction of a controlled approximate inverse (always easy) from uniform regularity under improving tolerance.

## Replay and archive draws

The replay checks the support rule and 458,643 exact rational mesh pairs at widths 2–4. The homotopy and lower bound are analytic, not mesh extrapolations.

* [Poisson wraparound shells](https://github.com/eliottcassidy2000/math/commit/6f921b29ae629a09c570e7aeda4b0f144b22488d) suggested matching the interior construction to a controlled boundary layer.
* [Changed-reader Fermat witnesses](https://github.com/eliottcassidy2000/math/commit/7f6d495e175d7f90d8403ee025a898e74a6e4d30) suggested measuring witness movement separately from the preserved read.
* [Formal-disk Kummer boundary](https://github.com/eliottcassidy2000/math/blob/5c61891c1ae54adc5e07391d4ad9e938b2ae179f/05-knowledge/results/fermat_habiro_formal_disks_kummer_boundary_20261210.md) suggested keeping the mark at the boundary while allowing an arbitrarily small interior reparametrization. This is an analogy, not a Kummer or crystalline identification.

```js
function fill(f,D){
 const H=f.slice().sort((a,b)=>b-a);let m=0,tot=0;
 for(let i=0;i<H.length;i++){
  tot+=H[i];m=i+1;if(m===H.length||m*H[m]<=tot-D)break;
 }
 const loss=tot-D,N=f.map(v=>Math.max(0,m*v-loss));
 if(loss<0||N.reduce((a,b)=>a+b,0)!==m*D||N.some((v,i)=>v&&f[i]===0))throw Error("support");
 return [N,m*D];
}
let tests=0;
for(let r=2;r<=4;r++){
 const D=5,X=[];
 function walk(a){
  if(a.length===r){if(Math.max(...a)===D)X.push([a,fill(a,D)]);return;}
  for(let z=0;z<=D;z++)walk([...a,z]);
 }
 walk([]);
 for(const [a,[p,d]] of X)for(const [b,[q,e]] of X){
   const num=p.reduce((v,z,i)=>v+Math.abs(e*z-d*q[i]),0);
   const norm=Math.max(...a.map((v,i)=>Math.abs(v-b[i])));
   if(r*D*num>4*Math.floor(r*r/4)*d*e*norm)throw Error("Lipschitz");
   tests++;
 }
}
console.log(tests);
```
