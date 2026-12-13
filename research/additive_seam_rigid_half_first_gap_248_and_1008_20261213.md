# A rigid half has an exact first gap above the pullback

**Status: PROVED.** Among 64-row boards containing an optimal 32-row affine half, the first score above 224 is **248**. Among 128-row boards containing an optimal 64-row affine half, the minimum is 960 and the first score above it is **1008**. The concurrent exact minimum and optimizer classification at [128](https://github.com/eliottcassidy2000/math/blob/cbe82d09d65583983f7c21ef8d6495adb5d7168e/research/additive-seam-128-exact-960-direction-fiber-clique-caps.md), [256](https://github.com/eliottcassidy2000/math/blob/e19235645bf7e44db1c27ca9c667aaba64ffb059/research/additive_seam_exact_256_recursive_fiber_caps_20261213.md), and [512 rows](https://github.com/eliottcassidy2000/math/commit/4d8811b5fff2623def968056b824e0d818ed1123) provide additional rigid-half inputs. The first two attainable scores in the corresponding half-optimal strata are (3968, 4064) at 256, (16128, 16320) at 512, and (65024, 65408) at 1024. These gaps do not assert the unrestricted next score or the unrestricted minimum at 1024.

Use the [rigid-half normalization and cross-distance bound](https://github.com/eliottcassidy2000/math/blob/94ea61d69056a21195ae0c7bdd45b4941b417a42/research/additive_seam_rigid_hyperplane_cross_cost.md) and [the direct equality join](https://github.com/eliottcassidy2000/math/blob/df579691a2e7b306dc18b9409ca55a99429de0e0/research/heraclitus_additive_seam_64_optimal_masks_rigidity_20261213.md). The general statement applies when the given half consists of eight parallel fibers of size r and the unrestricted minimum *on a half* is 8 binom(r,2). For the stated sizes this uses the known 32-row and 64-row optima and rigidity. The first score above the pullback value is exactly 6r more.

## Three minimum phase distances propagate to all eight

The rigid half H has eight r-point fibers F_a indexed by a in F₂³. Let δ_a be the fiber indicator, b the free transverse data on H, and d_a the distance of b+δ_a to the affine code of H. On H' each address occurs r times. A row x of address a has cross word b+δ_a+f_x for an affine f_x. As in the cited join bound, d_a+d_c≥2r for a≠c.

Suppose *three* distances equal r. Relabel so one of them is d_0. Absorb its minimizing affine word by shifting b and all opposite affine corrections; their cross words and internal tangential differences are unchanged. Now Q=supp(b+δ_0) has size r. For every other attaining index a, use one minimizing f_a. The support U_a of δ_0+δ_a+f_a has size at most 2r, because |Q|=|Q symmetric-difference U_a|=r. If f_a is zero, U_a=F_0 union F_a. Otherwise the minimum nonzero affine weight is 4r, and equality in |U_a|≥4r−2r forces f_a to have weight 4r with support containing F_0 and F_a. It is constant on fiber directions since it is constant on F_0. Its support on the quotient is an affine plane containing 0 and a. Then U_a consists of the other two fibers on that plane, whose addresses sum to a. In either case |U_a|=2r and Q⊆U_a.

The crucial injectivity is that **two distinct attaining nonzero indices cannot give the same pair of fibers**: in the first case the pair is {0,a}; in the second its nonzero sum is a and it avoids 0. If Q met two fibers, any U_a containing it would have to equal precisely their union, a contradiction. Therefore Q is a whole fiber. Then b is a sum of two fiber indicators modulo affine words, and all eight d_a=r: for any a, the affine correction described below reaches r, and the pair inequality prevents anything smaller.

Consequently either all distances equal r, or their sum is at least 8r+6. Indeed, if the smallest is r−e, e≥1, the other seven are at least r+e. If none is smaller than r, at most two can equal r unless all eight do, leaving at least six strictly above it. Since there are r rows per address on H', this second regime already incurs at least 6r extra cross errors. No parity assumption is needed.

## When all distances equal r, the minimizing rows themselves give an optimum

In the normalized gauge write Q=F_j, so b=δ_0+δ_j. The unique minimizing f_a is zero when a=0, a=j, or j=0. Otherwise it is the indicator of the quotient plane {0,a,j,a+j}. Uniqueness follows because two affine minimizing words could differ in at most 2r positions, less than affine minimum weight 4r. This gives the cross-error fiber F_(a+j).

This also determines every internal comparison on the opposite half, without assuming its error count. The linear part of f_a in address variables y is det(a,j,y), valid in the zero-correction cases as well. The tangential row covector is that linear part plus the reference pullback row, up to a common gauge. The correction to an internal comparison between addresses a and c is det(a+c,j,a+c)=0. Thus the minimizing opposite rows actually give the exact pullback mask on H'. Together with the cross translation this is a baseline board with 8 binom(r,2) errors in each half and 8r² cross errors.

For an actual opposite row differing from its unique minimizing affine word, write the change as g. Its cross cost increases by wt(g)−2|supp(g) intersect F_(a+j)|. A nonconstant affine g has weight 4r and hence costs at least 2r extra; constant g=1 costs exactly 6r extra and has zero tangential change. A tangent nonzero on the fiber direction meets F_(a+j) in exactly r/2, costing 3r extra across. Inside H' a single tangential change flips 4r comparisons, and it flips r/2 of the old within-fiber errors if nonzero on the fiber direction, otherwise zero. So its own internal increment is 3r or 4r respectively. Any single nonzero affine deviation therefore costs at least 6r combined.

For two deviating opposite rows, if one is a constant deviation it already spends 6r across, and the internal cost is at least that of the optimum. Otherwise each spends at least 2r across and contributes at least 3r when changed alone inside H'. Only the comparison between the two changed rows can affect additivity, by at most two. Thus the total increase is at least 4r+6r−2≥6r. For three or more changed rows the cross increment alone is at least 6r, and the opposite half cannot improve on its own optimal score. This handles all boards in the equal-distance regime.

Finally change only the transverse covector coordinate of one opposite row of a pullback. Every cross bit in that row flips, raising its cross cost from r to 7r; no within-half comparison changes. The fixed optimal half is untouched. Thus the gap increment 6r is attained. At r=4 this is +24, and at r=8 it is +48.

## Finite controls

The replay checks every transverse truth table at r=1 and r=2 for the distance gap and checks every one-row affine edit at the two target sizes. At r=4, the 63 changes split 56 at +24 and seven at +32; at r=8 the 127 changes split 120 at +48 and seven at +64. The proof of the multirow gap is analytic.

```js
const pop=x=>{let s=0;for(x>>>=0;x;x&=x-1)s++;return s};
function small(r){
 const m=8*r,F=Array(8).fill(0), A=Array(2*m).fill(0);
 for(let y=0;y<m;y++){
  F[y&7]|=1<<y;
  for(let a=0;a<2*m;a++)if((pop(y&(a&(m-1)))+(a>=m))&1)A[a]|=1<<y;
 }
 let minNonflat=Infinity, flat=0, maxFlatCounts=0;
 for(let b=0;b<2**m;b++){
  const D=F.map(x=>Math.min(...A.map(f=>pop(b^x^f))));
  if(D.every(d=>d===r)){flat++;continue;}
  minNonflat=Math.min(minNonflat,D.reduce((s,t)=>s+t,0)-8*r);
  maxFlatCounts=Math.max(maxFlatCounts,D.filter(d=>d===r).length);
 }
 if(minNonflat<6||maxFlatCounts>2)throw Error("syndrome control");
 return {r,flat,minNonflat,maxFlatCounts};
}
function singleRow(r){
 const m=8*r;let low=Infinity, hist={};
 for(let g=1;g<2*m;g++){
  let cross=0, internal=0;
  for(let y=0;y<m;y++){
   if((pop(y&(g&(m-1)))+(g>=m))&1)cross+=((y&7)===0?-1:1);
   if(y&&(pop(y&(g&(m-1)))&1))internal+=((y&7)===0?-1:1);
  }
  low=Math.min(low,cross+internal);
  hist[cross+internal]=(hist[cross+internal]??0)+1;
 }
 if(low!==6*r)throw Error("single row gap");
 return {r,low,hist};
}
console.log([small(1),small(2),singleRow(4),singleRow(8)]);
```
