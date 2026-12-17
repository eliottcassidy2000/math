# The inverse-square Artin envelope: exact capped bins and a moving-horizon obstruction

**PROVED for a scalar component.** This extends the [Artin mesh-factor calculation](https://github.com/eliottcassidy2000/math/blob/7c194e107d01a5fd98f060cde785fb1ab7dbcc50/research/heraclitus-artin-bin-mesh-factor-and-sharp-envelope.md). [Hardy's endpoint expansion](https://github.com/eliottcassidy2000/math/blob/a524b07a6098df998c29d1e48fb4d1b4807c4ef3/research/hardy-artin-adaptive-bin-sharp-second-order-cost.md) and the [third-order variance correction](https://github.com/eliottcassidy2000/math/blob/c47d39a43e9f366162b5552307e271705d2979a4/research/artin-scalar-adaptive-mesh-sharp-endpoint-and-variance-cost.md) handle the general fixed-interval scalar asymptotics. Here the goal is different: an exact solution at every cell count, including a hard physical length cap, and a hostile test for a growing horizon.

## An exact component: the log grid and its nonuniform limit obstruction

The isolated inverse-square term in M53280's scalar envelope has form f(x)=D u²/(u+x)², D,u>0. In this case set z_i=log((u+x_i)/u) and W=log(1+X/u). The scalar cost is exactly

    E = D u² sum_i (exp(z_{i+1}-z_i)-1)².

Since (exp(t)-1)² is strictly convex for t≥0, Jensen gives the unique exact optimal partition and cost for **every** R:
    
    x_i = u (exp(i W/R)-1),
    E_min = D u² R (exp(W/R)-1)².
    
For u=D=1, X=15: two cells optimally split at x=3 with cost 18; four at x=1,3,7 with cost 4; the one-cell cost is 225. These are exact rational checks, not approximate optimizer outputs. Normalize E_min by its leading term D u²W²/R. The ratio is ((exp(W/R)-1)/(W/R))². Hence even this isolated positive term has asymptotic relative ratio 1 **iff** W/R→0 along a family with moving X/u. For instance X/u=2^R-1 gives constant ratio 1/(log 2)², not 1. An estimate on a fixed compact interval does not pass to a growing horizon for free.

## A hard physical width cap: exact saturation, no search

Require each h_i≤H, H>0 and X≤RH. The unique optimum consists of an initial geometric grid in u+x, followed by a suffix of cells all having width H. Its parts and cost are determined by this algorithm: while the last width of the unconstrained equal-log grid exceeds H, peel off a rightmost physical cell of width H and solve the remaining shorter problem. Stop at the first feasible prefix. If k cells were peeled and n=R−k, the prefix on [0,Y] with Y=X−kH contributes D u² n ((1+Y/u)^(1/n)−1)². Each peeled cell contributes D u² H²/(u+Y+jH)² for j=0,…,k−1.

**Proof.** Existence follows on the closed width simplex. A zero-width cell cannot minimize: delete it and split a positive one (neither split piece exceeds H), reducing the objective by strict convexity of (exp(t)−1)² in the positive log increments. At an optimum a capped cell cannot immediately precede an uncapped one. Indeed, their log increments are strictly decreasing across that interface: the capped cell has greater physical width and a smaller starting u+x. Move their common wall slightly left, transferring log mass from the larger to the smaller increment and lowering the strictly convex sum. The first width decreases; the second, initially uncapped, can increase slightly. Thus all capped cells form a right suffix. If no cell is capped, the adjacent wall variations force equality of all log increments, giving the unconstrained optimum. When that unconstrained grid is infeasible, some cell must be capped and therefore the last one is capped. Pin it and repeat on the prefix. The unconstrained widths grow, so only the last needs testing; when feasible the unconstrained grid is uniquely minimizing by strict Jensen. This proves both the algorithm and uniqueness, including equality at the cutoff.

For positive integer u,X,H the number of peel steps can be decided with integer powers alone. In a prefix of length Y with n cells put U=u+Y. Its last unconstrained width is at most H iff U≤H or (U−H)^n≤u·U^(n−1). For u=D=1, X=15, R=4, H=4, this forces three peeled widths; the unique partition is 0,3,7,11,15, with exact cost 373/36. The unconstrained value is 4 and the uniform physical grid costs strictly more than 373/36. At H=X/R only equal physical widths are possible. The distinction between preserving an ordered address and retaining the legal metric length is also the point of [the marked staircase/survival atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md), not a quantitative transfer to prime-gap differences.

```js
function capCount(u, X, R, H) {
  if (u<=0n || X<=0n || R<=0n || H<=0n || X>R*H) throw Error('domain');
  let Y=X, n=R;
  for (;;) {
    const U=u+Y;
    if (U<=H || (U-H)**n<=u*U**(n-1n)) return R-n;
    Y-=H; n--;
  }
}
if (capCount(1n,15n,4n,4n)!==3n ||
    capCount(1n,15n,4n,8n)!==0n ||
    capCount(1n,7n,3n,3n)!==1n) throw Error('incorrect tail');
```

## Two-sided width bounds, and a cap threshold that reads the hidden scale

If every width lies in [m,H], with 0<m≤H and Rm≤X≤RH, any optimum has a prefix of width m, a middle equal-log run, and a suffix of width H. Besides the cap argument above, a free cell cannot precede a minimum-width cell: the former's log increment is larger, and shifting the common wall left is admissible and improves the sum. Equal log increments on the remaining free run follow by varying each internal cut. This includes cases with no free cell. For m=H the answer is forced by feasibility. Otherwise enumerate the two saturated counts k,l with k+l≤R. For n=R−k−l>0 put U=u+km and V=u+X−lH. The only candidate in that chart uses n equal log increments between U and V. Retain it iff the first and last middle widths lie in [m,H]; if n=0 instead require km+lH=X. Evaluate the corresponding costs and take the least. This exhaustive O(R²) candidate formula gives the true minimum; it does not assert a general nonlinear-mesh uniqueness result under both bounds. It complements [minimum-width and seam asymptotics](https://github.com/eliottcassidy2000/absolute-shtuka/blob/f01443ce020fc8af55d920ad2dfdf82102ab2d4f/research/artin-adaptive-bin-integer-seam-rounding-and-minimum-width.md) for the single inverse-square component.

A physical cap distinguishes envelopes whose equally spaced mass-coordinate tapes do not. For fixed X and R≥2, the first binding threshold is

    H_*(u)/X = (1-q^(1/R))/(1-q),  q = u/(u+X).

It decreases strictly from 1 to 1/R as u increases: it is the chord slope from q to 1 of a strictly concave function q↦q^(1/R). So a single *exact threshold value* identifies u uniquely, regardless of the coefficient D. This is not a single yes/no test at a prescribed cap, and cannot identify D. It restores exactly the spatial scale lost in the [mass-tape inverse-square degeneracy](https://github.com/eliottcassidy2000/math/blob/ec53b70449f162400e245f95196881fd57dd8eae/research/artin-optimal-bin-tape-reconstructs-centered-slope.md).

## Scope at the formal interface

The original proof's common normalization B and same-bin rule are tied to a single grid. Even demanding every adaptive cell be contained in a source cell cannot retain any freedom at the same budget: with R uniform source cells and R adaptive cells covering the same interval, each source cell needs at least one adaptive cell, hence the meshes must coincide. Unequal bins would need a new local normalization or a proof that the bin membership comparisons still compose. The scalar gain above does not establish either requirement, and the inverse-square term alone must not be substituted for the rest of the positive envelope.
