# Trimming wedges raises the 243-row ternary seam floor to 380

An unrestricted ternary covector board with 243 rows has at least **380 zero pairs**. The 27-fiber construction supplies 972 zero pairs at this size; attainment of the lower bound is not asserted. By averaging over affine five-flats, the zero fraction at all higher ternary ranks is at least 380/29,403. This strengthens [Littlewood's 362 floor](https://github.com/eliottcassidy2000/math/blob/0311179b9a7e782fbcd2382fa395436fe6bfa6dd/research/littlewood_ternary_seam_243_truncated_wedge_floor362_20261213.md) by deleting the part of the wedge statistic that can be artificially concentrated at high-degree rows.

## Reserve two neighbors before restricting

Let G be the zero graph on the 243 finite rows, with M edges. At each vertex choose two of its incident edges, or all if it has fewer than two. Call a wedge reserved if at least one of its two edges belongs to its center's choices. At degree d the number of reserved wedges is
```
     f(d) = max(0,2d−3).
```
In particular the total of reserved wedges is at least 4M−729. Every such wedge belongs to at least 13 affine four-flats: its affine span has dimension one or two, and a fixed affine two-plane in F₃⁵ lies in exactly 13 affine hyperplanes. In a given flat F, the global choices restrict to at most two incident edges per row, so the number of global reserved wedges lying there is at most Σ_(x∈F) f(deg_F x). This uses the same globally reserved edges in all flats, not independently exhausted local wedge budgets.

## Bound the trimmed statistic by the local cover surplus

Write m for a flat's local zero count and τ for its minimum vertex-cover size. Let D=m−τ, and let k be the number of local vertices with degree at least two. The [local envelope proof](https://github.com/eliottcassidy2000/math/blob/0311179b9a7e782fbcd2382fa395436fe6bfa6dd/research/littlewood_ternary_seam_243_truncated_wedge_floor362_20261213.md) gives, for the degree-minus-one values x_i at nonisolated vertices, Σ x_i ≤3D and the sum of the largest k values ≤D+binom(k,2). Hence
```
Σ f(deg_F x) = 2 Σ_(i=1)^k x_i − k
             ≤ U(D) = max_{0≤k≤3D} [2 min(3D,D+binom(k,2)) − k],
```
where terms with min(3D,D+binom(k,2))<k are omitted, and the empty term is zero. All vertices of degree zero or one contribute zero. If only an upper bound on D is available, U is monotone so it can still be used.

Set e=m−39, using the [81-row floor](https://github.com/eliottcassidy2000/math/blob/9e12d8fa37c2015d132fb901bcc0171dfd7a0e5a/research/littlewood_ternary_seam_projective_cap_floor39_20261213.md). I claim U(D)≤151e/15 for every e≥0. For 0≤e≤16 use the same cap/cover scan as Littlewood's 362 proof and the short integer check below. In particular e=15 gives upper surplus 27 and U(27)=151, the maximizer of this slope bound. For e≥17, the independent-set bound α≤55 on the 82-point graph with infinity gives τ≥27, so D≤e+12. Also U(D)≤6D−3 for D≥1: the largest x_i is at most D (the k=1 constraint), so the total 3D requires at least three positive entries, while one or two entries contribute at most 2D or 4D before subtracting their count. Equivalently the displayed max gives the same bound (for k=1,2 use D or D+1). Hence U(D)≤6e+69≤151e/15 for e≥17.

There are 363 affine four-flats; each global edge lies in 40. Therefore the necessary inequality is
```
         13(4M−729) ≤ (151/15)(40M−39·363).
```
At M=379, its left side is 10,231 and the right side is 151·1003/15<10,231. As the right-minus-left difference increases strictly with M, every smaller M with nonnegative total excess is excluded as well. Negative total excess is already impossible by the local floor. The 27-fiber pullback has 27·binom(9,2)=972 as a genuine upper bound.

## Short integer check

```js
const cap=[0,1,2,4,10,30],C2=k=>k*(k-1)/2;
function cover(m){
 for(let a=55;a>=1;a--){
   const t=82-a,d=54-a+(a%3===1?1:0),w=Math.floor(d/2);
   if(t<=m&&(w>=cap.length||2*t-m<=cap[w]))return t;
 }
 throw Error(m);
}
function U(D){
 let v=0;for(let k=1;k<=3*D;k++){
   let t=Math.min(3*D,D+C2(k));if(t>=k)v=Math.max(v,2*t-k);
 }return v;
}
for(let e=0;e<=16;e++){
 const D=39+e-cover(39+e);
 if(15*U(D)>151*e)throw Error([e,D,U(D)]);
 if(e===15&&(D!==27||U(D)!==151))throw Error("peak");
}
if(15*(6*17+69)>151*17||90>=151)throw Error("tail");
if(13*(4*379-729)*15<=151*(40*379-39*363)||13*4*15>=151*40)throw Error("floor");
console.log("243-row floor: 380");
```

This is a finite geometric lower bound and its affine averaging consequence. It neither assumes translation invariance nor yields a classification of equality masks.
