# A pure interaction of every order in a frozen Gilbreath cone

The [actual mod-sixteen pairs](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md) show that first-order data miss a two-gate interaction. The obstruction has unbounded order in the frozen model, even with one marked source.

For r≥1 set I=4^r−1 and N=2I. In the flat Pascal gauge sum all paths from (0,0) to (N,I), with moves (a,j)→(a+1,j) or (a+1,j+1), and weight 2 times the product of the visited signs. Only the r marks m_j (j=1,...,r) at (5·4^(j−1)−2,4^j−1) can vary, with factor 1−2m_j. The transported answer modulo 2^(r+2) is exactly **2^(r+1) times the AND of the r marks**. At r=3 the single source at index 63 and depth 126 has a mod-32 bit no proper active subset reveals. Worst-case adaptive XOR-query cost is exactly r: the all-one branch must isolate a single word, and a path of k parity answers leaves an affine subspace of dimension at least r−k.

## Proof

In coordinates x=j and y=a−j, put B_h=3·4^h for h=0,...,r−1 and B_{−1}=B_r=0. The successive segments through the gates have (Δx,Δy)=(B_h,B_{h−1}), h=0,...,r, summing to (I,I). Expand the sign factors. The coefficient for a subset of s marked gates is 2(−2)^s times the product of binomial bridge counts. For any bridge joining original segments l,...,u, both rail counts contain B_l,...,B_{u−1}. Each B occupies two disjoint binary columns, and every common column causes a carry regardless of the entering carry. The binomial valuation counts those carries (by v₂(n!)=n−popcount(n)), so each omitted gate costs at least two powers of 2. A nonempty proper monomial has valuation at least 1+s+2(r−s)≥r+2. With every gate present all bridge counts are odd by disjoint binary support. The full monomial therefore has valuation exactly r+1. The flat coefficient 2·C(2I,I) has valuation 1+2r≥r+2.

Every face fixing *some mark to zero* is invisible; the same is not claimed for faces fixing a mark to one. Among functions vanishing on those faces and divisible by 2^(r+1) modulo 2^(r+2), exactly one bit remains. Cubical gluing must retain the r-fold difference or prove it vanishes; agreement only on faces anchored at zero cannot force that bit away.

## Archive transfers

- [Catalan residue optimization](https://github.com/eliottcassidy2000/abstract-structures/commit/80960b609a824a34f664a5be067ba7f1d25709d5): follow the augmentation filtration to a support threshold; here omitted marks have an explicit binomial valuation price.
- [Berggren and square-sum marks](https://github.com/eliottcassidy2000/abstract-structures/commit/82ef5aa9b815c332fe2a1335df9c74f146b3a3a7): hold both endpoints and source fixed while interior marks vary.
- [Modular doubling interval decoding](https://github.com/eliottcassidy2000/abstract-structures/commit/5be69355bbc7c99c4a1fc2f1f8b1678f4c7f00d3): track information at joins rather than through marginal readings. Two binary columns per boundary hide skipped joins at the nominated precision.

Scope: independent frozen comparison signs. The theorem supplies neither arbitrary-order consecutive-prime witnesses nor a rule at the prime-2 wall, and does not give a filtration of ordinary Hamiltonian-path counts.

## Exact replay

8,178 nonempty monomial valuations at orders 1–12 and 30 direct cone evaluations at orders 1–4.

```js
function cash(x,y){let c=0,s=0;while(x||y){c=(x%2+y%2+c)>=2?1:0;s+=c;x=Math.floor(x/2);y=Math.floor(y/2);}return s;}
let checks=0,direct=0,examples=[];
for(let r=1;r<=12;r++){
 let B=4**r,N=2*(B-1),I=B-1,a=[0],j=[0];
 for(let h=1;h<=r;h++){a.push(5*4**(h-1)-2);j.push(4**h-1);} a.push(N);j.push(I);
 for(let mask=1;mask<(1<<r);mask++){
  let p=0,v=1; for(let h=1;h<=r+1;h++)if(h===r+1||(mask&(1<<(h-1)))){
   let x=j[h]-j[p],y=a[h]-a[p]-x;v+=cash(x,y)+(h===r+1?0:1);p=h;
  }
  if(mask===(1<<r)-1?v!==r+1:v<r+2)throw Error("valuation");checks++;
 }
 if(r<=4){
  let values=[],mod=2**(r+2);
  for(let mask=0;mask<1<<r;mask++){
   let row=Array(N+1).fill(0);row[I]=2;
   for(let d=N-1;d>=0;d--){
    let h=a.indexOf(d),use=h>=1&&h<=r&&(mask&(1<<(h-1)));
    row=row.slice(0,-1).map((v,k)=>((v+row[k+1])*(use&&k===j[h]?-1:1)+mod)%mod);
   }
   values.push(row[0]);direct++;
  }
  if(values.slice(0,-1).some(x=>x!==values[0])||((values.at(-1)-values[0]+mod)%mod)!==mod/2)throw Error("direct");
  examples.push([r,N,I,values[0],values.at(-1)]);
 }
}
console.log({checks,direct,examples});
```

## Shorter construction: depth Θ(2^r), with an exact run criterion

For a single source of weight 2 and r ordered gates, write the r+1 consecutive lattice increments as pairs `(x_h,y_h)`. The response **minus the flat value** is exactly the desired top-bit AND modulo 2^(r+2) if and only if:

1. Each individual increment has odd binomial path count.
2. Every run of ℓ consecutive increments, for 2≤ℓ≤r, has binomial valuation at least ℓ.

Indeed, the full coefficient tests (1). Keep all gates except the ℓ−1 consecutive gates inside the run: its valuation must be at least r+2, which is exactly (2). Conversely every proper, nonempty subset of gates omits one or more runs, with valuation at least the total number omitted plus one; this is enough. The constant term additionally vanishes exactly when the whole run has binomial valuation ≥r+1.

Now use increments `(0,1),(1,2),(2,4),...,(2^(r−1),2^r)`. Each is odd. A linear run of length ℓ contains ℓ−1 overlapping occupied binary columns in its two rail sums. The carry propagates through one more column occupied only by the upper rail, giving valuation exactly ℓ for ℓ≥2. This includes the whole run. The total depth is **3·2^r−2**, and source index is 2^r−1. Thus the pure cubic occurs at depth 22 instead of 126. This construction uses one column per boundary and deliberately propagates the *last* carry across a singleton, unlike the two-column guards above.

No construction in this single-source, ordered-gate model can have asymptotically smaller depth. In the baseline-free variant the whole binomial has valuation ≥r+1; in a binomial of order N there can be at most floor(log₂N) binary carries. Thus N≥2^(r+1). If only reference-subtracted purity is required and r≥2, either length-r run must have duration ≥2^r, so N≥2^r+1. The proof also separates unchanged lower-order coefficients from true lower-order invisibility even when the constant is nonzero.
