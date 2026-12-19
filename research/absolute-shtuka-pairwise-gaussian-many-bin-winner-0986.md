# Orthogonal high-bin contrasts give a winner constant above 0.986

Extend [the one-bin square-root lower bound](./absolute-shtuka-pairwise-gaussian-winner-square-root-sharp-order.md) and the [two-bin construction](./absolute-shtuka-pairwise-gaussian-winner-two-bin-square-root.md). With all scores having exact independent standard Gaussian **pair laws**, the liminf of √n times the largest possible named winner quota is **strictly above 0.986**. The construction uses 20 ordered bins and an exact orthogonal covariance cancellation. This is a lower bound, not a sharp constant claim.

## General ordered bin construction

Fix positive rationals a_1,…,a_r, set A_i=Σ_(j≤i) a_j, and assume a_i A_(i+1)≥1 for i<r. Take K² rivals plus a marked U, for K large and divisible by a fixed common denominator specified below. The high bins, numbered highest to lowest, have lengths a_i/K in uniform-score coordinates. Their mean rival counts are K a_i. For i<r put
```
v_i = (−a_1,…,−a_i,A_i,0,…,0),     v_r=−(a_1,…,a_r)
c_i = a_(i+1)/(a_i A_i A_(i+1)),     c_r=1/(a_r A_r).
```
When U falls in bin i<r, set the count vector to K(a+v_i) with probability c_i/(1+c_i), and to K(a−c_i v_i) otherwise. When U falls in the lowest marked bin r, use the analogous two atoms with odds c_r, but activate that lottery only with probability 1−A_r/K and otherwise use the baseline K a. For U below all marked bins always use the baseline. The positive and negative deviations have zero conditional mean. Nonnegativity of the only potentially problematic count in the nonwinning atom for i<r is precisely a_i A_(i+1)≥1. All counts are integral for multiples K of the common denominators of a, v_i and c_i v_i; their sums are O(K) and fit inside K² eventually.

After sampling counts, assign rival labels uniformly without replacement to the bins and independently sample their positions uniformly inside assigned bins. For any rival its conditional score given U is uniform, since all count means given U are the baseline. It remains to check pairs of rival labels.

## A diagonal calculation with the rank-one correction kept

Use the inner product weighted by 1/a_j. The v_i are orthogonal: for i<j, the negative part of v_j on the support of v_i gives zero inner product because v_i has coordinate sum zero. For i<r their squared lengths are A_i A_(i+1)/a_(i+1), while v_r has squared length A_r. Writing Δ=diag(a), this gives
```
Σ_i a_i c_i v_i v_iᵀ = Δ.
```
The two-atom conditional variance, before activation, is K² c_i v_i v_iᵀ. Weighting by the marked bin probabilities a_i/K and the last activation factor yields the unconditional covariance
```
K Δ − a aᵀ.
```
Indeed the last correction subtracts A_r a_r c_r v_r v_rᵀ=a aᵀ. This is exactly the multinomial covariance for K² independent marks with bin probabilities a_i/K. Together with the baseline first moments it gives all correct cross-bin and same-bin factorial second moments, including the low bin as the remaining count. The uniform label assignment and uniform positions therefore give every pair of rival scores the independent uniform law. The Gaussian quantile map gives the requested exact Gaussian pairs.

The winning atom empties the first i bins when U is in bin i. Thus the limiting lower constant is
```
Σ_i a_i c_i/(1+c_i).
```
Taking the next available K multiple and discarding surplus rivals gives the same liminf for all sizes, since successive K have ratio tending to one. With equal rational widths tending to 1/√2 this scheme, as r grows, already gives the lower constant (1/√2)Σ_(i≥1) 2/(i(i+1)+2)≈0.97132. Uneven widths improve it.

## A certified rational profile

Take the a_i equal to the following integers divided by 1000:
```
712,693,448,388,346,314,290,270,272,291,
323,373,444,547,700,940,1349,2143,4058,11429.
```
The exact verification below checks all feasibility inequalities and certifies the lower constant strictly above 986/1000. No numerical optimizer is used in the proof.
```js
const a=[712,693,448,388,346,314,290,270,272,291,323,373,444,547,700,940,1349,2143,4058,11429].map(BigInt);
let A=0n,L=0n;const S=10n**12n;
for(let i=0;i<a.length;i++){
 A+=a[i];const b=a[i],c=a[i+1];
 if(c!==undefined){
  if(b*(A+c)<1000000n)throw "negative count";
  // a_i c_i/(1+c_i) with denominators 1000 kept exactly.
  L+= S*1000n*b*c/(1000000n*c+b*A*(A+c));
 }else L+=S*1000n*b/(1000000n+b*A);
}
if(L<=986n*S/1000n)throw L;
```

The [Gaussian pair quota triangle](./absolute-shtuka-gaussian-pair-data-sharp-three-column-quota-region.md) has a different finite-size regime, and the [proper-marginal height envelope](./absolute-shtuka-gaussian-bounded-density-sharp-height-envelope.md) constrains a larger collection of marginal distributions. The [actual-prime noisy signs](./gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md) provide a distinct example of allocating errors to named positions; here the essential budget is a signed covariance correction. No other arithmetic source axioms are claimed.
