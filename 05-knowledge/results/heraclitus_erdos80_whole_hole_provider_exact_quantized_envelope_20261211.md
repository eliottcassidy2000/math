# The exact critical book curve for equal whole-hole providers

2026-12-11. **PROVED in a restricted provider model.** This extends [the Steiner constructions](erdos80_steiner_shared_holes_critical_attainment_gap_erdos_20261211.md) and is motivated by [signature rounding at unrestricted equality](erdos80_critical_equality_quantization_signature_rounding_erdos_20261211.md). It is not a quantitative gap for unrestricted graphs.

A balanced bipartite core has g groups on each side, all of size d. Its cross edges are precisely the pairs with different labels. Independent provider vertices attach to arbitrary sets of whole groups on either side; their left and right label sets need not agree. All other vertices are isolated. Every edge must lie in a triangle.

Put L=n^(2/3). For any cap 0<β<4^(−1/3), the smallest attainable leading normalized deficit (n²/4−e)/(nL), subject to book size B/L≤β+o(1), is
```
κ_whole(β) = min_(m≥1 integer) [ β/(2m) + m/(8(m+1)β²) ].
```
The minimizing integer is max(1,ceil(8β³/(1−4β³))), with a tie to its successor when that quotient is an integer.

## Capacity and matching construction

If a provider selects nonempty sets P,Q, its edge to label i in P has d(|Q|−1_(i in Q)) pages, and symmetrically. Put m=floor(B/d). Both sets have size at most m+1. If one has size m+1 the other is a subset, and the number of covered present ordered label pairs is m times the size of that subset. If neither has size m+1, the capacity is at most m². Thus the ceiling is m(m+1), uniquely achieved when P=Q and |P|=m+1. Since every present core edge needs a provider, at least g(g−1)/(m(m+1)) providers are required.

For a sequence at bounded normalized deficit and B=O(L) there must be two or more core labels, since otherwise this model has no triangles. A provider that covers a present core edge forces B≥d. Each nonisolated provider has degree at most 2(B+d)=O(L). If s counts the noncore slots, the upper edge count (n−s)²/4+O(sL) gives s=O(L), since the loss in the square alone is at least ns/4. Thus g=(n−s)/(2d) tends to infinity. Subtracting the gd² missing core edges and allowing O(sL)=o(nL) provider edges gives
```
(n²/4−e)/(nL)=(s+d)/(2L)+o(1)
             ≥ λ/2+(1−o(1))/(8m(m+1)λ²)+o(1),  λ=d/L.
```
This is uniform even when m grows: the multiplicative-error term is bounded at bounded deficit. As λ≤(β+o(1))/m and β³<1/4≤m²/[2(m+1)], the lower-bound function λ/2+1/[8m(m+1)λ²] is decreasing throughout the allowed interval. Substitute the right endpoint. The lower envelope is locally Lipschitz because its summands have uniformly bounded derivatives on any compact subinterval of β>0. For each fixed m the linked Steiner construction with block size m+1 and d/L→β/m attains that summand: every core edge has one page, every edge to a provider has md, and its rounding errors are o(L) in the slot and hole ledger. Finally
```
κ_(m+1)−κ_m = −β/[2m(m+1)] + 1/[8β²(m+1)(m+2)].
```
The sign changes once from negative to positive, proving the integer rule.

## Exact gap at a switch

Write s_m=1+1/m and s_*=1/(2β^(3/2)). Relative to the continuous critical bound κ_cont=(β^(−1/2)−β)/2 the excess is
```
κ_m−κ_cont = (β/2)(sqrt(s_m)−s_*/sqrt(s_m))².
```
It vanishes exactly at the Steiner points. At the switch between m and m+1, s_*²=s_m s_(m+1); the common excess is (β/2)(sqrt(s_m)−sqrt(s_(m+1)))², asymptotic to 4^(−1/3)/(8m⁴). Unequal provider label sets cannot smooth these switches within the model. The unrestricted equality rounding theorem does not imply that unrestricted graphs at the switches obey this envelope.

## Finite replay

```js
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n};
for(let g=2;g<=8;g++)for(let u=1;u<1<<g;u++)for(let v=1;v<1<<g;v++){
  const a=pc(u),b=pc(v),r=pc(u&v),m=Math.max(a-(r===b),b-(r===a));
  if(a*b-r>m*(m+1) || (m>0&&a*b-r===m*(m+1)&&!(u===v&&a===m+1)))
    throw Error([g,u,v,m]);
}
for(let j=1;j<=600;j++){
  const B=j/1000,m=Math.max(1,Math.ceil(8*B**3/(1-4*B**3)));
  const f=k=>B/(2*k)+k/(8*(k+1)*B**2);
  for(let k=1;k<=100;k++)if(f(m)>f(k)+1e-12)throw Error([B,m,k]);
}
```
