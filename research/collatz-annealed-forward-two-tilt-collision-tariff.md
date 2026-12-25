# Annealed all-word Collatz gain from a two-tilt collision moment

This is a different quantifier from the [uniform per-forward-cylinder .1352477 bound](https://github.com/eliottcassidy2000/math/commit/6e0192a28ca49dc8edb115268e454c5746ad5f9e). Here we average over the actual dyadic prefix, **not** condition on a particular surviving prefix or a suffix-dependent ternary mask. It complements the [fixed-prefix quota](https://github.com/eliottcassidy2000/each-problem/commit/d937156a76d5b5397fc4a4f029084e6c3065e822), with a distinct event and distinct measure. No new exclusion has been charged to the finite least-seed carrier.

Let k inverse odd steps be allowed from any physical forward shortcut root of length r≤δk, where the forward prefix has leading slope at least one. The event tested is existence of a strictly contracting leading-slope inverse word with k odd inverse steps (no restriction on its exponents, aside from the slope and legality). In natural density at each fixed k, the union over these r has bound O(k² exp(−cδ k)) for every

    δ < .3197527772565... .

This improves the prior *unconditional* estimate obtained by simply averaging its uniform .1352 envelope; it is not a uniform guarantee inside a worst chosen cylinder.

## Reverse-read the actual physical forward prefix

Let x=3/8, z=1/2, L=log₂ 3, eta=ln5+L ln(x). Define P_{w,p}(a) as the residue law of Y_p for independent geometric gaps of tilt w, as in the preceding proof. For a fair forward parity word of length r, with p odd steps, read the odd positions backwards. Their distances from the end are E_1<...<E_p≤r, so the pinned residue of the forward root is exactly Y_p=Σ_j 3^(j−1) 2^(−E_j) mod3^p. This is the actual affine carry, not an independently randomized address. Each such gap list of length p with E_p≤r corresponds to one parity word of probability 2^(−r). As 2^(−r)≤2^(−E_p), the unnormalized residue distribution of these p-odd prefixes is bounded *pointwise* by P_{1/2,p}(a). (Conditioning on an initially odd seed costs at most a factor two.)

Consequently
    E[1_{p odds} M_p(a)] ≤ 3^p Σ_a P_{x,p}(a) P_{z,p}(a),
    M_p=3^p P_{x,p}.

This bound averages over the named forward roots, so an arbitrary additional restriction of the event can only lower its unnormalized probability. It does not justify dividing by the density of that restriction.

## Two-tilt collision tariff

Let D_{w,p}=Σ_a P_{w,p}(a)^2 be the collision mass. Then D_{w,p+q}≤D_{w,p}D_{w,q}: condition on both first gap lists. The lower p digits must match. Given that match, the upper q digits on each side are independent unit-affine images of the same law P_{w,q}. The equality probability is at most D_{w,q} by Cauchy–Schwarz and invariance of the l² norm under residue permutations. Thus Cauchy–Schwarz between the two tilts gives
    Σ_a P_{x,p}(a) P_{z,p}(a) ≤ sqrt(D_{x,p}D_{z,p}).

The same upward-rounded 12-trit recursion used previously certifies, with B=10^15,
    B² D_{x,12} ≤ 174420551397239197400496508,
    B² D_{z,12} ≤ 12871427622029810244781701.
The product of these two integer bounds times 16^24 is at most B^4 times 7^24. Hence for b=7/16,
    Σ_a P_{x,p}(a)P_{z,p}(a) ≤ b^(−11)b^p.
Unlike the earlier max atom this measures an actual **two-history** overlap. This is the probabilistic analogue of the archived [Cartesian interaction variance](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/research/shannon-crypto-notes-122-cartesian-sample-anova-exact-variance-allocation.md); compare [Perron marked packing overlap](https://github.com/eliottcassidy2000/each-problem/commit/a48c55e2f45cb1dd50ac11d1ebaa7fc0c9ab9002) for preserving the actual common address rather than multiplying isolated supports.

Exact replay, outward rounding as in the previous proof (T(u)=4u+1 has a single cycle). The returned arrays are integer upper probabilities, not normalized empirical frequencies.

```js
const B=10n**15n;
function upper(a,d){
 let A=[B],D=BigInt(d*d),N=BigInt(a*a);
 for(let h=1;h<=12;h++){
  let M=A.length,S=Array(M),u=0,v=(D*B+D-N-1n)/(D-N);
  for(let i=0;i<2*M;i++){
   v=A[u]+(N*v+D-1n)/D;
   if(i>=M)S[u]=v;
   let s=u-1;while(s<0||s%4)s+=M;u=s/4;
  }
  let G=Array(3*M).fill(0n);
  for(let y=1;y<3*M;y++)if(y%3){
   let e=y%3===1?2:1,j=((2**e*y-1)/3)%M;
   let f=e===1?d*(d-a):a*(d-a);
   G[y]=(BigInt(f)*S[j]+D-1n)/D;
   if(G[y]>B)G[y]=B;
  }
  A=G;
 }
 return A.reduce((s,v)=>s+v*v,0n);
}
const a=upper(3,8),c=upper(1,2);
if(a!==174420551397239197400496508n||
 c!==12871427622029810244781701n||
 a*c*16n**24n>B**4n*7n**24n)throw Error('certificate');
```

## Combine the two measures correctly

Given a dyadic prefix, the remaining ternary digits are Haar on its pinned coset. Apply the previous all-history weighted sum with inverse cost E<kL−pL+r. Averaging its Markov bound over the actual p-odd prefixes and using the two-tilt collision estimate yields

    Pr(p odds and some eligible inverse word)
       ≤ b^(−11) exp[−eta k+r ln(1/x)+p(ln(3b)−L ln(1/x))].

For a nondecreasing forward slope p≥r/L. The p coefficient is negative. Thus for each p in this range, the bound is
    ≤ b^(−11) exp[−eta k+r ln(3b)/L].

For r≤δk and δ<.3197527772565, p≤r≤k, so the conditional moment formula applies. Summing over p,r costs O(k²), proving the claim. The slope-decrease affine exceptions at fixed r have zero natural density; this says nothing about interchanging the k→∞ and seed-height limits. A smaller ancestor at equal leading slope is not counted by the strict event.

The key contrast: the previous conditional tariff must budget max atoms. On the physical unconditioned forward parity ensemble, the two tilted laws share a named ternary address, so their collision moment pays for it. To use this for the surviving positive wall one still needs either the actual conditional mass of those surviving prefixes or a deterministic argument forcing the required join. See [Zeckendorf prefix selection](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/05-knowledge/results/session313_zeckendorf_target_selection_20261113/PREFIX_SELECTION.md), [conditional cylinder moments](https://github.com/eliottcassidy2000/math/blob/911b8381ed2a99d4ae213234ba5813d5d205fdaf/05-knowledge/results/erdos25_conditional_cylinder_second_moment_erdos_20261213.md). 
