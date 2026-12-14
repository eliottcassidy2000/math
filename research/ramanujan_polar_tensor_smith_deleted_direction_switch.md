# Deleting a polar direction trades ternary torsion for free kernel

In each factor of a categorical tensor of k Brouwer–Haemers graphs, delete r_i parallel triangle directions, with 0≤r_i≤3. Put R=Σr_i. For the integral triangle-by-vertex matrix the Smith entries are:
- **R=0:** 5k+1 copies of 3, with all remaining columns unit, as in the [full polar tensor](https://github.com/eliottcassidy2000/math/blob/a653d7adf4944f61d4336ae896cc3727d258957e/research/ramanujan_polar_tensor_triangle_integral_smith_exponent_three_20261214.md).
- **R>0:** exactly 2R zero columns, 5k−R copies of 3, and all other columns unit.

For example, deleting one direction in each factor gives dimension 2k over the rationals, dimension 6k over F₃, and precisely 4k nonunit torsion entries. No 9-entry appears. The whole switch occurs on the explicit [norm-lift/polar direction family](https://github.com/eliottcassidy2000/math/blob/e70951dee7b11976763dab3077d51ead9d511875/research/ramanujan_erdos600_norm_lift_brouwer_haemers_polar_direction_switch_20261214.md).

## Base checks for any one, two, or three deletions

Over any algebraically closed field of characteristic other than three, Fourier characters diagonalize the triangle line equations. A character survives iff its linear functional over F₃ does not vanish on any retained direction. A nonzero functional vanishes on either one or four of the ten isotropic directions: write A(h)+bt+cz in the form Q(h)−tz, and either solve an affine linear equation (c=0) or complete the square to a norm level (c≠0). The single intersections are exactly the tangencies, one hyperplane per isotropic point. Thus with at most three deletions the only surviving characters are the two nonzero multiples of the tangent functional for each deleted direction. This proves rank 81−2r in characteristic zero and at all primes other than three, excluding all non-3 torsion.

Any three distinct isotropic directions are equivalent under the linear isometries and similitudes of this form: move the first to vertical, use a norm shear to move the second to the t-axis, then multiply h by a nonzero quadratic-extension scalar and scale z by its norm to move the third to horizontal representative h=1 at t=1. Both axes remain fixed by that last map. Using `layers` and `T` from the [full-base replay](https://github.com/eliottcassidy2000/math/blob/a653d7adf4944f61d4336ae896cc3727d258957e/research/ramanujan_polar_tensor_triangle_integral_smith_exponent_three_20261214.md), append:
```js
const deleted=["0,0,0,1","0,0,1,0","1,0,1,1"];
const canon=v=>String(v.map(x=>mod(x*v.find(y=>y),3)));
for(let r=1;r<=3;r++){
 const Tsmall=T.filter(row=>{
   const a=row.indexOf(1), b=row.indexOf(1,a+1);
   return !deleted.slice(0,r).includes(canon(V[b].map((x,i)=>mod(x-V[a][i],3))));
 });
 const out=[Tsmall.length,...layers(Tsmall,3,2)];
 if(String(out)!==String([270-27*r,76-r,5-r]))throw Error(out);
}
```
The two 3-adic layers, counted without free columns, are (75,4), (74,3), (73,2). Their sums already reach the rational rank, so no entry can have valuation ≥2.

## Constant triangle charge explains the discontinuity

In a full factor the homogeneous kernel modulo 3^a is pure top-digit ternary torsion of dimension six. A constant charge λ in the image is divisible by three (the full base augmented check), and for a basepoint-normalized function such a charge must actually be zero: subtract λ/3, use the homogeneous kernel, and evaluate at the basepoint. Its normalized choices therefore give five copies of Z/3, and no charge parameter.

For a deleted direction, its tangent functional L takes each of its three values once on every retained line. The indicator of L=1 gives triangle charge **one over the integers**, and vanishes at the origin. Consequently a normalized function of constant charge λ is λ times that indicator plus a normalized homogeneous solution. The latter has 2r−1 free coordinates and 5−r torsion coordinates modulo 3^a: evaluation at the origin splits off one free coordinate, since the integral function of L with values (1,−1,0) is in the kernel and equals 1 there.

Across factors the [rectangle decomposition](https://github.com/eliottcassidy2000/math/blob/a653d7adf4944f61d4336ae896cc3727d258957e/research/ramanujan_polar_tensor_triangle_integral_smith_exponent_three_20261214.md) gives c+Σ f_i and the sole scalar equation 3c+Σ λ_i=0. Connectivity holds because ≥7 retained directions span the space (a hyperplane contains at most four) and every factor has triangles. If at least one factor is deleted, its unit charge parameter eliminates that equation with a unit pivot. Counting normalized free coordinates and the remaining scalar parameters gives 2R free coordinates, and the torsion count is 5k−R. Over other primes the same decomposition has the same free dimensions and no torsion. This is a finite cap-one graph result, not an extremal conclusion for Erdős #600.
