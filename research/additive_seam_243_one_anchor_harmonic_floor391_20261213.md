# One reserved edge per row raises the 243-row ternary floor to 391

**Status: PROVED (with a small exact cover-table check).** On the unrestricted ternary covector board with 243 named rows, there are at least **391 zero pairs**. Higher ranks have zero density at least 391/29403 by affine averaging. The exhibited upper count at 243 remains 972; attainment of the lower bound is not asserted.

The two ingredients are [Hardy's fixed reservation of edges before restricting a wedge count](https://github.com/eliottcassidy2000/math/commit/f280f92f7fd758257c91a9375d8908ce8d327397), which gave 380, and the [81-row projective-cover table](https://github.com/eliottcassidy2000/math/blob/0311179b9a7e782fbcd2382fa395436fe6bfa6dd/research/littlewood_ternary_seam_243_truncated_wedge_floor362_20261213.md). Here reserve **one**, not two, at each nonisolated row, and retain the harmonic rather than linear independent-set estimate.

## One anchor and the harmonic local bound

If the global zero graph has M edges and v nonisolated rows, reserving one incident edge at each nonisolated center marks exactly 2M−v wedges. Each lies in at least 13 affine four-flats, so their total number of sightings is at least 13(2M−243). In an 81-row flat with m edges and u nonisolated rows, at most 2m−u of those wedges can appear, because the globally reserved edge either persists or disappears at each center. The flat does not get to designate a replacement edge.

Let τ be the minimum vertex cover of the local graph. For a uniform random order of its nonisolated vertices, those preceding all their neighbors form an independent set of expected size Σ 1/(deg+1). By Cauchy–Schwarz this sum is at least u²/(2m+u). Therefore
```
τ ≤ 2mu/(2m+u),      u ≥ 2mτ/(2m−τ).
```
Given the tensor-cap lower cover bound t=t(m), use τ≥t to bound the integer u. The earlier linearized degree-sum inequality also gives 2m−u≤3(m−t). With e=m−39, use
```
U(e) = min(3(m−t), 2m−ceil(2mt/(2m−t))).
```
For e=0,…,18 the exact cover scan below certifies U(e)≤24e/5. In particular e=15 gives m=54, t=27, u≥36, and U≤72. The linearized estimate alone gives 81 here. For e≥19, t≥27 from the independent-set cap, so u≥27 and U≤2e+51≤24e/5. The use of the local nonisolated population, rather than all 81 rows in the harmonic estimate, is essential.

There are 363 four-flats and each edge lies in 40 of them. The necessary global inequality is
```
13(2M−243) ≤ (24/5)(40M−39·363).
```
At M=390 the left side is 6,981, exceeding the right side 34,632/5. The right-minus-left side is increasing in M, so every smaller M is impossible as well (negative excess is already excluded by the 81-row floor). This is a lower bound, not a reconstruction result or an assumption on maximum degree.

## Replay

```js
const cap=[0,1,2,4,10,30];
function cover(m){
 for(let a=55;a>=1;a--){
   const t=82-a,d=54-a+(a%3===1?1:0),w=Math.floor(d/2);
   if(t<=m&&(w>=cap.length||2*t-m<=cap[w]))return t;
 }
 throw Error(m);
}
function ceilDiv(a,b){return Math.floor((a+b-1)/b);}
for(let e=0;e<=18;e++){
 const m=39+e,t=cover(m),u=ceilDiv(2*m*t,2*m-t);
 const U=Math.min(3*(m-t),2*m-u);
 if(5*U>24*e || (e===15 && U!==72))throw Error([e,t,u,U]);
}
if(5*(2*19+51)>24*19 || 5*2>=24)throw Error("tail");
const M=390;
if(5*13*(2*M-243)<=24*(40*M-39*363) || 5*13*2>=24*40)throw Error("floor");
console.log("243-row unrestricted ternary minimum >= 391");
```
