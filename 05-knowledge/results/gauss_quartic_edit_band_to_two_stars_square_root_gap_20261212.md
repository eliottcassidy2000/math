# The quartic edit band reaches two saturated stars minus O(√n) edits

This extends [Euler's exact halfway range](https://github.com/eliottcassidy2000/math/commit/9d3e64d957382f1a9b179a3648f251c23a506e9a) and uses the [exact saturated hub ledger](https://github.com/eliottcassidy2000/math/commit/4c9d7ab7fbf043ce0711d1f72f138e6289353d0f). Define the arc edit distance s as the smallest support size modulo switching and global reversal, and h=floor((n−1)/2). For h≥3200 and
```
s=h+t,    1≤t≤h−ceil(3√h),
```
the exact minimum quartic distance is
```
s(n−3)(n−s−1)+2(n−1)t(h−2).
```
The equality cases stay unchanged: an h-star and another t-edge star, or a triangle at t=3. The additional support may lie entirely inside the larger star's leaves, or entirely outside them in odd order only. This does not assert the last O(√h) radii.

## A disjoint-pair estimate charging the whole degree tail

Write U(F) for disjoint unordered pairs among s edges, and D for maximum degree. Since
```
Σ_v deg(v)^2 = Σ_(uv∈F)(deg(u)+deg(v))
             ≤ Ds + Σ_(uv∈F) min(deg(u),deg(v)),
```
charge the small endpoint by thresholds. If V_j is the set of vertices of degree at least j, the last sum is Σ_j e(F[V_j]). Since |V_j|≤2s/j, it is at most Σ_j min(s,2s²/j²)≤2√2 s^(3/2)+s, splitting at ceil(√(2s)). Consequently
```
U(F) ≥ s(s−D)/2 − √2 s^(3/2).
```

**Sharper at a half-degree cap.** If s≥3200 and D≤s/2, then U(F)≥s²/4−s. For D≤9s/20 this already follows from the degree-tail inequality because s²/40≥√2 s^(3/2). Otherwise delete a maximum hub and call the residual graph H, with r=s−D edges, largest degree D'≤D, and x=r−D=s−2D≤s/10. We show U(H)≥x(D−2):
- If D'≥r/2, the second-hub estimate gives (r−D')(D'−2) by counting pairs meeting that hub just once. Its minimum over [r/2,D] is at an endpoint. The endpoint r/2 yields r²/4−r≥s²/16−11s/20≥s²/20≥x(D−2); the other gives exactly x(D−2).
- If D'<r/2, apply the degree-tail bound in H. It gives r²/4−√2 r^(3/2)≥s²/16−√2(11s/20)^(3/2)≥s²/20, because s≥3200.

Adding r(D−2) disjoint pairs between the first hub and H gives U(F)≥(2s−3D)(D−2). This expression decreases for 9s/20≤D≤s/2, so the lower bound is s²/4−s.

## Apply the estimate to the signed four-cycle ledger

An edit-minimal support has maximum degree D≤h. Let B=s(n−3)(n−s−1). The [quartic ledger](https://github.com/eliottcassidy2000/math/commit/30ac52c8e487d22714b9f8b582cfc43fc1d5872d) gives w_4≥B+2(n−5)U(F), since the remaining length-three-path and cycle contribution is nonnegative.

- If D≤s/2, the sharper bound gives U(F)≥s²/4−s>ht: the difference is (h−t)²/4−s≥9h/4−2h>0. Hence w_4>B+2(n−5)ht≥B+2(n−1)t(h−2).
- If s/2<D<h, apply the hub ledger at its **actual** degree D. All crossing and exterior correction coefficients are nonnegative because D≤h. Thus w_4≥B+2(n−1)(s−D)(D−2), which is strictly above the proposed minimum by 2(n−1)(h−D)(D−t−2)>0.
- The only remaining case is D=h. Apply the prior exact ledger and its equality classification. The given extremizers are edit-minimal: singleton switches cannot help, every other switch has cut size at least 2(n−2)≥2s, and the complement of any cut has size at least binom(n,2)−floor(n²/4)≥2s.

The use of small endpoints repairs the low-degree range without assuming the remaining edges all hit the second hub. The high-degree range keeps the actual hub charge, rather than discarding it to get a global degree-only bound.

## Replay

The checks exercise the quantitative inequalities and both explicit placements; the degree estimates and equality proof are analytic.
```js
const ok=(x,s)=>{if(!x)throw Error(s)};
let controls=0,inside=0,outside=0;
for(let s=3200;s<=4000;s++){
 ok(s>=3200,"low hub squared-margin");
 ok(s/80>=(11/20)**1.5*Math.sqrt(2*s),"residual generic charge");
 for(let d=Math.ceil(9*s/20);2*d<=s;d++){
  const r=s-d,u=s-2*d;
  ok(r*r/4-r>u*(d-2),"second hub endpoint");
  ok((2*s-3*d)*(d-2)>=s*s/4-s,"monotone high-degree ledger");
  controls++;
 }
}
for(const h of [3200,3600,5000,10000,50000]){
 const cap=h-Math.ceil(3*Math.sqrt(h));
 for(const t of [1,Math.floor(h/2),cap])for(const n of [2*h+1,2*h+2]){
  const s=h+t,B=s*(n-3)*(n-s-1), target=B+2*(n-1)*t*(h-2);
  ok(s*s/4-s>t*h,"middle gap");
  ok(2*(n-2)>=2*s&&n*(n-1)/2-Math.floor(n*n/4)>=2*s,"minimum gauge");
  ok(B+2*(n-5)*t*(h-2)+8*t*(h-2)===target,"inner star");inside++;
  ok(B+2*(n-5)*t*h===target+(n%2===0?4*t:0),"exterior parity");outside++;
 }
}
console.log({controls,inside,outside});
```
