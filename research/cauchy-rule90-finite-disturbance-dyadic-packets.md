# Rule 90: exact dyadic boundary packets for finite disturbances

Fix an observed site at 0 on the integer line, and let a finite change to a binary initial row be supported in [-D,D]. Write its folded difference as a_d = e_d XOR e_{-d} for 1≤d≤D. This is a statement about propagation of a public finite perturbation; the background row may be arbitrary because Rule 90 is additive.

For every dyadic P>D, the difference in the observed column is zero on [P,2P-D), and its last D bits in that shell are independent of P. At time 2P-q, 1≤q≤D, the common packet is

    b_q = XOR_{s≥0, q+2s≤D, s & (q-1)=0} a_{q+2s}.

The coefficient of a_q is always 1. In particular, the rightmost nonzero index among the b_q equals the rightmost nonzero index among the a_d. Thus a disturbance at distance r that is not canceled by its reflected partner has its first effect in each sufficiently large shell exactly at 2P-r. Every D-bit packet can occur. Reflection-symmetric disturbances have no effect for t>0 (the central bit itself can affect time 0).

## Proof

The [Pascal representation](https://wolframscience.com/nks/notes-2-1--pascals-triangle-and-rule-90/) factors the impulse row as the Laurent polynomial product of (z^i+z^{-i}) over powers of two i present in t. Signed exponents are distinct: at the largest differing sign, its power exceeds the sum of all smaller powers. At t=P+j the exponent with largest chosen sign positive is positive, and is P-j+2s for a submask s of j. Reflected exponents have the same coefficient; zero never occurs at positive time. At t=2P-q we have j=P-q, the complement of q-1 within the lower log2(P) bits. Therefore the submask test is exactly as displayed. Back substitution in decreasing d gives packet surjectivity.

If the packet has w>0 ones, every sufficiently large full dyadic shell contributes exactly w to the disagreement count. Up to time T this gives w log2(T)+O_D(1) disagreements. Such a nonzero difference is not eventually periodic (unboundedly many ones, with unbounded zero gaps). This is a complete classification for finite perturbations at one fixed spatial site of Rule 90, not a statement about Rule 30.

## Archive transfer and limit

[Gilbreath's dyadic wall-shell chart](https://github.com/eliottcassidy2000/math/blob/3745a4f807bfd7901434f02cb23442be339b5d8d/research/gilbreath_dyadic_wall_shell_rank_one_xor_per_scale_20261214.md) already writes the relevant Pascal eligibility as a disjoint-bit test. Here the no-carry mask on the near-boundary shell is q-1, not the full absolute time. Importantly, the fixed position in the symmetric automaton is not Gilbreath's leading wall: the one-sided update has coordinates x=t+2i in the symmetric rule, so that a fixed one-sided index is a moving spatial ray. Nor does the shell calculation bound any integer gap heights. The comparison isolates precisely which geometry the lacunary effect requires.

## Independent local-update replay

The expected stencil below is checked against direct synchronous evolution, for 154,896 site/time coefficients.

```js
let checks=0;
for(const P of [16,32,64,128,256,512]){
 const D=Math.min(80,P-1), a=new Uint8Array(4*P+5), b=a.slice(), c=2*P+2;
 a[c]=1;
 let u=a,v=b;
 for(let t=0;t<2*P;t++){
  if(t>=P)for(let d=-D;d<=D;d++){
   const q=2*P-t, s=(Math.abs(d)-q)/2;
   const expected=+(s>=0 && Number.isInteger(s) && (s&(q-1))===0);
   if(u[c+d]!==expected)throw Error(JSON.stringify({P,t,d,expected}));
   checks++;
  }
  for(let j=c-t-1;j<=c+t+1;j++)v[j]=(u[j-1]||0)^(u[j+1]||0);
  [u,v]=[v,u];
 }
}
console.log(checks);
```
