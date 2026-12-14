# Four possible degree profiles at 651 cap-one edges on 62 vertices

The [unrestricted cap-one upper bound 651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md) leaves a putative graph on 62 vertices with 651 edges. Every such graph has only degree 22 above degree 20, with one of the following four profiles:
- 36 degree-22 vertices and absolute negative half-degree charges (1,1,1,1,1);
- 37 degree-22 vertices and negative charges (1,1,1,1,1,1), (2,1,1,1,1), or (2,2,1,1).
All other vertices have degree 20. These are only necessary conditions, not a solution.

## Collapse and off-diagonal Gram refinement

Let h count positive charges x=d/2−10, P be their sum, L=P−31. The [paired charge budgets](https://github.com/eliottcassidy2000/math/blob/dba41f782dba28d093c9b9cfb36b62912637ab03/research/hardy_erdos600_order62_unrestricted_cap_one_upper_654_20261214.md) give L≤26, ruling out x≥3 by the neighborhood budget. Fermat's summed inequality (same source as the 651 ceiling) is 7h−3P≥124 and 10h+P≤434, so P≤47. If a charge-two vertex exists then P≥42 by the neighborhood bound. There are P−h such vertices, each meeting at least 23−L pages that contain no other high: use k_v+a_v≥20x_v+10−27 in Fermat's notation. The supply of those pages is at most 434−10h−P. The first loop below rules this out. Hence h=31+L≤39; previous certificates already exclude L≤4.

In the centered Gram argument use X=Π(6I+J) and K=(6I+J)². The matrix M of missed high incidences is entrywise nonnegative. Rather than a row-norm Cauchy estimate, `(ΠKΠ)_(uv)≥−578/h` entrywise: K is nonnegative and its row sums are at most 17². Since the mass of M is ≤2Δ, where Δ is total pages missed by highs, the M error is at most 1156Δ/h. Here Δ≤4h−124, and the original trace lower bound with this tighter error now excludes h=38 and 39.

For L=5 and 6, use the [charge-dependent γ_a weight](https://github.com/eliottcassidy2000/math/blob/dba41f782dba28d093c9b9cfb36b62912637ab03/research/hardy_erdos600_order62_unrestricted_cap_one_upper_654_20261214.md) and the [signed cubic test](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md). Use λ=10.390 and shift 5.349 for L=5, and λ=10.711 and shift 5.507 for L=6. The Perron and trace inequalities then exclude every negative partition except the listed four. The exact checks are:
```javascript
for(let h=1;h<=62;h++)for(let P=42;P<=47;P++){
 if(P<=h||P>2*h||7*h-3*P<124||10*h+P>434)continue;
 if((P-h)*(54-P)<=434-10*h-P)throw Error("high charge");
}
for(const h of [38,39]){
 const delta=4*h-124;let lo=Infinity;
 for(let s=2*(11*h-217);s<=11*h;s+=2){
  const num=h*h*(-36*h+11*s)-2*h*(36*(s-h)+120*s+110*s)+(s-h)*(36*h+23*s);
  lo=Math.min(lo,num);
 }
 if(12*lo<=1156*delta*h)throw Error("off-diagonal trace");
}
const part=(n,l=1)=>!n?[[]]:Array.from({length:Math.max(0,n-l+1)},(_,i)=>i+l).flatMap(a=>part(n-a,a).map(q=>[a,...q]));
for(const [L,lam,shift,keep] of [
 [5,10390n,5349n,["1,1,1,1,1"]],
 [6,10711n,5507n,["1,1,1,1,1,1","1,1,1,1,2","1,1,2,2"]]
]){
 for(const q of part(L).filter(a=>!keep.includes(a.join(",")))){
  let n=0n,d=1n;for(const a of q){const b=lam+1000n*BigInt(9-a);n=n*b+1000000n*BigInt(a*(10-a))*d;d*=b;}
  if(n>(lam-8000n)*d)throw Error("Perron");
 }
 const h=31+L,s=2*(11*h-217);
 const U=1000000n*(1100n-2n*shift)*BigInt(s)+1100n*shift*shift*BigInt(h)+(lam-1100n)*(lam+shift)**2n;
 if(U>=0n)throw Error("trace");
}
```
