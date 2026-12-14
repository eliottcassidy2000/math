# A 648-edge cap-one graph at order 62 cannot have 31 high vertices

The [648 upper bound and equality window](https://github.com/eliottcassidy2000/math/blob/c8c6670dc8605a1dca9129b5f783cd135d304cd4/research/erdos600_order62_cap_one_upper_648_pair_budget_20261214.md) put every degree above 20 at exactly 22, with 31–35 such vertices. Here we exclude the bottom endpoint: a 648-edge candidate needs **32–35 degree-22 vertices**. It is still not an exclusion of all equality cases.

Assume h=31. Then the aggregate negative half-degree charge is L=h−28=3. On high vertices let J be the adjacency, d_v its row sum, a_v the negative-neighbor charge, and δ_v=7−d_v+a_v the missed-page count. The [weighted Gram certificate](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md) gives C=J+M/10, λ₂(C)≤1.1, nonnegative cubic trace, and tr C²≥250. Its standard cubic bound contradicts the graph whenever a verified Perron cap λ gives
    
    (1.1−2r)·250 + 1.1·r²·31 + (λ−1.1)(λ+r)² < 0.

## Use the low-charge budget on actual high edges

When there are three negative sites of charge −1, each a_v lies in 0,…,3. Adjacent high vertices have only one common neighbor, so the sets of their negative neighbors can intersect in at most one site. Thus on any J-edge uv we have a_u+a_v≤4. The prior Perron proof also supplies Σ_{u∼v in J}a_u≤27−8a_v. Use the positive weight vector with values
   
    F = (10000,11428,12214,12197)

at a_v=0,1,2,3. The M contribution costs at most 2δ_v max(F)/10. In maximizing the J row under the two neighbor restrictions, extend its list by δ_v formal zero-charge neighbors to reach 7+a_v. These extra entries pay for the M term since F₀≥max(F)/5. Exact bounded enumeration of each row type gives upper sums
   
    (85498,97712,104424,104284).

They are all strictly below 8.56 F. Thus λ≤8.56 and r=4.45 excludes this charge case.

The other partitions of L=3 are (2,1) and (3). They need no new edge restriction: apply the per-negative-type Perron bound in [Neményi's degree-profile argument](https://github.com/eliottcassidy2000/math/blob/8f03be27050c40855ecb38be5d3d755cdf995c03/research/erdos600_order62_651_single_degree_profile_centered_gram_20261214.md), with base 7 rather than 8. It suffices that λ≥7+Σ_a a(10−a)/(λ+9−a) over the negative magnitudes. For (2,1) use (λ,r)=(8.58,4.47), and for (3) use (8.46,4.53). These give strict contradictions too.

## Exact replay

```js
const F=[10000,11428,12214,12197], wanted=[85498,97712,104424,104284];
for(let a=0;a<=3;a++){
 let mx=0;
 function go(z,rem,charge,w){
  if(z===4){if(rem===0)mx=Math.max(mx,w);return;}
  for(let n=0;n<=rem&&charge+n*z<=27-8*a;n++)
   if(!n||a+z<=4)go(z+1,rem-n,charge+n*z,w+n*F[z]);
 }
 go(0,7+a,0,0);
 if(mx!==wanted[a]||100*mx>856*F[a])throw Error("weighted row");
}
// x and r are in hundredths. Clear denominators before comparing.
for(const [x,r,expect] of [[856,445,-12054404],[858,447,-4788610],[846,453,-48310174]]){
 const v=(110-2*r)*250*10000+110*r*r*31+(x-110)*(x+r)**2;
 if(v!==expect||v>=0)throw Error("cubic");
}
// 8.58 >= 7+16/(8.58+7)+9/(8.58+8); 8.46 >= 7+21/(8.46+6).
if(158*1558*1658<10000*(16*1658+9*1558)||146*1446<210000)throw Error("Perron cap");
```

The archive route is the [high-pair Gram cut](https://github.com/eliottcassidy2000/math/blob/4084f79084cbef82b1b98d4a2830c94988861cd5/research/erdos600_order62_strict_comparison_high_pair_gram_exclusion.md): a degree histogram forgets whether two specific high vertices can be adjacent. In that cut the witness was the outside-column overlap. Here a separate small color set of negative vertices sharpens the Perron weights directly.
