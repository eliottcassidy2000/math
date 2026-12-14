# Erdős #600 at order 62: cap one has at most 648 edges

The [previous unrestricted bound](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) excluded 657 and 654. A pair-degree budget in the same high-vertex Gram method excludes 651, giving **F₁(62)≤648**. The known cap-two witness also has 648 edges. Equality of these two bounds is **not** a strict comparison: a cap-two witness with 649 edges, or an exclusion of 648 edges at cap one, would suffice.

## Charge 2 and higher cannot occur

Suppose there are 651 edges and T=217 unique pages. Use x=d/2−10, H={x>0}, h=|H|, P=Σ_H x, and L=P−31. No page can contain three highs since its degree sum is at most 64. If k_v counts the pages through high v that contain no second high, and a_v sums the negative weights of its neighbors, the local count gives k_v+a_v≥20x_v−17. Also Σ_H k_v≤K=434−10h−P. The same summed bound as in the earlier note gives 7h−3P≥124. Together with 10h+P≤434 these give 31≤h≤39 and L≤18. Charge at least 3 would need a_v≥19x_v−27≥30 because k_v≤10+x_v. If there are r≥1 charge-two vertices and the other highs have charge one, then P=h+r and L≥11. Summing their individual inequalities gives r(23−L)≤K. The first tiny loop in the replay checks there is no integer (h,r) satisfying these constraints. Hence every high degree is 22 and h=31+L.

## Low L: change the polynomial shift

In the [weighted Perron Gram certificate](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md), use P(x)=(11/10−x)(x+26/5)^2 instead of the shift by six. The Gram matrix, eigenvalue cap, nonnegative cubic trace, and Perron proof are unchanged. For L=0,1,2,3,4 use the rational Perron upper bounds 8,8.55,9.06,9.54,10. The all-but-first sum is bounded above by (1.1−2·5.2)·2(11h−217)+1.1·(5.2)^2h−P(λ). It is strictly negative in each case, checked below.

## High L: retain the pair budget and the support of the error

Now h=36,…,39. Write J for the induced high adjacency and d_u for degrees in J, s=Σd. For any pair of high vertices u,v, their neighborhoods outside H have sizes 22−d_u and 22−d_v, in only 62−h places. The common-neighbor bound is at most 11 for nonadjacent vertices (one per triangle through u), and exactly one for adjacent vertices. Consequently
    d_u+d_v≥h−29 always, and d_u+d_v≥h−19 along an edge.
Since d_v≤11, a positive degree is at least h−30. There is at most one isolated vertex, and if present all remaining degrees are at least h−29. Also s≥2(11h−217) by the high incidence count. These are the only degree restrictions enumerated.

The [centered Gram calculation](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) gives
    0 ≥ 12 tr Xᵀ(J−I)X + tr MXXᵀ,
with X=Π(6I+J), M the missed-page correction, Π the centering projection. The total mass of M is at most 2δ for δ=8h−s+18L (negative incidences cost at most 18L). Crucially M is supported on distinct *nonadjacent* high pairs: the diagonal and adjacent entries vanish exactly. Before centering, (6I+J)^2 has just the nonnegative (J²)_uv term at those positions. Its row sums are at most 289, and its total sum is ||(6I+J)1||²≥(6h+s)²/h. Therefore
    tr MXXᵀ ≥ −2δ [578/h − (6h+s)^2/h³].
For t=Σd² and w=dᵀJd the trace numerator R=h²tr Xᵀ(J−I)X is
    R = h²(−36h+11s) −2h[36(s−h)+12(t−s)+w−t] +(s−h)(36h+12s+t).
Bound w≤Σd³ by 2ab≤a²+b² on each edge. The replay enumerates only labeled-degree **histograms**, allowing any graph satisfying the displayed bounds and even s. It verifies strict positivity of 12hR−2δ[578h²−(6h+s)²], contradicting the Gram inequality. No graphs, triangle packings, or local fiber assignments are enumerated.

| h | Degree histograms checked | Minimum integer margin |
|---:|---:|---:|
| 36 | 8,095 | 13,623,136 |
| 37 | 1,115 | 74,402,704 |
| 38 | 117 | 129,817,344 |
| 39 | 6 | 280,115,528 |

```javascript
function check(){
let surviveHigher=0;
for(let h=31;h<=39;h++)for(let r=1;r<=h;r++){
 const P=h+r,L=P-31,K=434-11*h-r;
 if(7*h-3*P>=124&&L>=11&&K>=0&&r*(23-L)<=K)surviveHigher++;
}
if(surviveHigher)throw Error("degree 24 not excluded");
const small=[];for(const [L,u] of [800,855,906,954,1000].entries()){
 const h=31+L,s=2*(11*h-217),c=520;
 if((u-800)*(u+800)<90000*L||u+800+100*L>5*(u+800))throw Error("Perron test");
 const v=(110-2*c)*s*10000+110*c*c*h+(u-110)*(u+c)**2;
 if(v>=0)throw Error("cubic test");small.push(v);
}
const rows=[];
for(let h=36;h<=39;h++){
 let minimum=1e15,n=0,arg=null;
 const lo=2*(11*h-217);
 function calc(s,t,w){
  if(s<lo||s%2||s>8*h+18*(h-31))return;
  const delta=8*h+18*(h-31)-s;
  const R=h*h*(-36*h+11*s)-2*h*(36*(s-h)+12*(t-s)+w-t)+(s-h)*(36*h+12*s+t);
  const margin=12*h*R-2*delta*(578*h*h-(6*h+s)**2);n++;
  if(margin<minimum){minimum=margin;arg=[s,t,w,delta];}
 }
 function rec(d,k,s,t,w){
  if(s+11*k<lo)return;
  if(d===11){calc(s+11*k,t+121*k,w+1331*k);return;}
  for(let j=0;j<=k;j++)rec(d+1,k-j,s+j*d,t+j*d*d,w+j*d*d*d);
 }
 rec(h-30,h,0,0,0);rec(h-29,h-1,0,0,0);
 if(minimum<=0||n===0)throw Error("trace test");
 rows.push({h,n,minimum,arg});
}
return {small,rows};
}
console.log(check());
```

## The 648-edge equality window

The same check localizes any cap-one graph attaining 648 edges. Every high degree is 22, and there must be **31 through 35 high vertices**; equivalently, the aggregate negative charge L lies between 3 and 7.

Indeed at e=648 the slack constants are T=216, C=26, D=28. The summed inequality becomes 2h−P≥24; together with P≥h, P≥28 and 10h+P≤432 this gives 26≤h≤39 and L≤26. Charge at least 3 requires a_v≥31, impossible. If r≥1 has charge 2, the necessary conditions are L≥12 and r(24−L)≤K=432−11h−r. Only (h,r,L,K)=(38,14,24,0) survives. There every charge-two vertex is adjacent to every negative vertex, since their k_v vanish and a_v≥24=L. There must be more than one negative vertex (each negative weight is at most ten). Any negative pair would then share at least 14 neighbors, whereas the lower degree of the pair permits at most nine common neighbors. This excludes charge two.

For charge-one highs, L=h−28. The weighted cubic test uses shift 4.2 and Perron bounds 7,7.58,8.12 to exclude L=0,1,2. The centered trace uses the same pair budget at h=36,…,39, taking δ=7h−s+18L and s≥2(11h−216); it excludes all four cases. The remaining h=31,…,35 are not excluded here.

```javascript
function check(){
let surviveHigher=0;
for(let h=26;h<=39;h++)for(let r=1;r<=h;r++){
 const P=h+r,L=P-28,K=432-11*h-r;
 if(2*h-P>=24&&L>=12&&K>=0&&r*(24-L)<=K){if([h,r,L,K].join()!=="38,14,24,0") throw Error("extra possible charge");surviveHigher++;};
}
if(surviveHigher!==1)throw Error("degree 24 not excluded");
const small=[];for(const [L,u] of [700,758,812].entries()){
 const h=28+L,s=2*(11*h-216),c=420;
 if((u-700)*(u+800)<90000*L||u+800+100*L>5*(u+800))throw Error("Perron test");
 const v=(110-2*c)*s*10000+110*c*c*h+(u-110)*(u+c)**2;
 if(v>=0)throw Error("cubic test");small.push(v);
}
const rows=[];
for(let h=36;h<=39;h++){
 let minimum=1e15,n=0,arg=null;
 const lo=2*(11*h-216);
 function calc(s,t,w){
  if(s<lo||s%2||s>7*h+18*(h-28))return;
  const delta=7*h+18*(h-28)-s;
  const R=h*h*(-36*h+11*s)-2*h*(36*(s-h)+12*(t-s)+w-t)+(s-h)*(36*h+12*s+t);
  const margin=12*h*R-2*delta*(578*h*h-(6*h+s)**2);n++;
  if(margin<minimum){minimum=margin;arg=[s,t,w,delta];}
 }
 function rec(d,k,s,t,w){
  if(s+11*k<lo)return;
  if(d===11){calc(s+11*k,t+121*k,w+1331*k);return;}
  for(let j=0;j<=k;j++)rec(d+1,k-j,s+j*d,t+j*d*d,w+j*d*d*d);
 }
 rec(h-30,h,0,0,0);rec(h-29,h-1,0,0,0);
 if(minimum<=0||n===0)throw Error("trace test");
 rows.push({h,n,minimum,arg});
}
return {small,rows};
}
console.log(check());
```
