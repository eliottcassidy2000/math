# Total chart counts and rare periods without subgroup inversion

For the [same-direction projective banks](https://github.com/eliottcassidy2000/math/blob/52fed4d2acc38fdf34b944f0df23844318b91403/research/projective_binary_same_direction_all_bank_sizes_marked_chart_inventory.md), put Q=q/2=2^n. An infinity-marked bank type is counted by one m-subset of the F₂-vector space of size Q; if H is its exact additive period subgroup, it contributes |H| rational chart classes in an odd containing-extension multiplier and 2|H| in an even multiplier. Exactly one of those classes has finite rational members. The same assertions are unmarked for m≥3 by the intrinsic-infinity theorem in the cited source.

Summing the inventory gives the simple exact total
$$
 \ell\left[\binom Qm+(Q-1)\binom{Q/2}{m/2}\right],
 \qquad
 \ell=1\text{ for odd multiplier, }\ell=2\text{ for even},
$$
where an indivisible binomial argument gives zero. The number of populated classes is always binom(Q,m). In particular the quotient distribution can be counted without first finding each exact period stratum. Over Q=8,m=4 there are 70 populated chart types and 42 additional empty types at odd multiplier; at even multiplier the total is 224, of which again only 70 are populated.

## Moments count ordered periods, not distinct banks

In the uniform same-direction class distribution, for integer r≥0,
$$
 \mathbb E|H|^r=
 \sum_{d=0}^{\min(n,r)}
 \binom rd_2\left(\prod_{i=0}^{d-1}(Q-2^i)\right)
 \frac{\binom{Q/2^d}{m/2^d}}{\binom Qm}.
$$
A specified d-subspace U is contained in H exactly when the subset is a union of U-cosets; this gives the binomial ratio. An ordered r-tuple spans dimension d in [r choose d]_2·∏_(i<d)(Q−2^i) ways: choose the kernel of the map from F₂^r and an embedding of its quotient. Count tuples of periods to get the moment formula. The total chart expression is r=1. Sampling a uniform chart rather than a uniform bank biases this distribution by |H|; the factor ℓ cancels between weights and total.

## Sharp rare-period law, including the two-coset exception

Suppose 2^d divides m and put Q′=Q/2^d, k′=m/2^d. For 3≤k′≤Q′−3,
$$
 \Pr(\dim H=d)=
 \bigl(1+O(1/Q')\bigr)
 \binom nd_2\frac{\binom{Q'}{k'}}{\binom Qm}.
$$
The error is uniform in k′ and d (as Q′ grows) and is exactly zero when k′ is odd. In fact, conditioned on U⊂H for a given d-space, the mask downstairs is a uniform k′-subset of the quotient. If k′ is even, the probability of any extra period is at most
$$
 (Q'-1)\frac{\binom{Q'/2}{k'/2}}{\binom{Q'}{k'}}=O(1/Q').
$$
For the bound, complement to k′≤Q′/2. For even k′≥4 the binomial ratio decreases with k′ in steps of two: successive ratios of ratios are (k′+1)/(Q′−k′−1) up to the midpoint. The value at four is O(Q′^−2). Sum the conditional calculation over U; an outcome with exact dimension d contributes once, whereas all multiple inclusions are part of the controlled error.

The boundary k′=2 is genuinely different. Whenever U is a period, the two selected quotient addresses have exactly one nonzero translation exchanging them. Therefore no outcome with dimension exactly d occurs among those banks: the period has dimension d+1. The same is true at k′=Q′−2 by complement. The upper-tail probability in these cases is the sum of incidences divided by 2^(d+1)−1, since a (d+1)-space contains that many d-subspaces. For k′=1 or Q′−1 the quotient period is always trivial, so the incidence formula is exact for dimension d. Indivisible k′ gives no such period.

For example with dense m even and α=m/Q bounded away from the endpoints, the fraction of banks with a nontrivial period is asymptotic to √2(Q−1) exp(−QH(α)/2), by the d=1 formula and Stirling. Such banks overwhelmingly have a one-dimensional period. In the chart-weighted distribution the rare fraction is asymptotically twice as large: E(|H|;|H|>1)=E|H|−1+Pr(|H|>1). For m odd there is no correction at all.

The [marked perspective atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/1fc4d8ad6c20d13846545f0b8656e04476d12cb8/concepts/rooted-cycle-observations/README.md) warns that changing the sample unit changes its distribution even when the same carriers appear. Here the change is literal size bias by the period order, while a rational mark survives in only one chart per bank. This is a finite chart count, not an arithmetic frame or absolute-shtuka claim.

The replay checks 136 moment identities by enumerating all masks through quotient size 16.

```javascript
function audit(){
 let checks=0,example=null;
 function C(n,k){if(k<0||k>n||k%1)return 0n;let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;}
 function g(n,d){let a=1n,b=1n;for(let i=0;i<d;i++){a*=2n**BigInt(n-i)-1n;b*=2n**BigInt(d-i)-1n;}return a/b;}
 for(let n=1;n<=4;n++){
  const Q=2**n, S=Array.from({length:Q+1},()=>Array(n+1).fill(0n));
  for(let mask=0;mask<1<<Q;mask++){
   let m=0,per=0;for(let i=0;i<Q;i++)m+=mask>>i&1;
   for(let v=0;v<Q;v++){let y=0;for(let i=0;i<Q;i++)if(mask>>i&1)y|=1<<(i^v);if(y===mask)per++;}
   S[m][Math.log2(per)]++;
  }
  for(let m=0;m<=Q;m++)for(let r=0;r<=3;r++){
   let a=S[m].reduce((x,y,d)=>x+y*2n**BigInt(d*r),0n),b=0n,inj=1n;
   for(let d=0;d<=Math.min(n,r);d++){
    if(d)inj*=BigInt(Q-2**(d-1));b+=g(r,d)*inj*C(Q/2**d,m/2**d);
   }
   if(a!==b)throw Error([n,m,r]);
   if(Q===8&&m===4&&r===1)example={trivial:String(S[m][0]),planes:String(S[m][2]),oddTotal:String(a)};
   checks++;
  }
 }
 return {checks,example};
}
console.log(audit());
```
