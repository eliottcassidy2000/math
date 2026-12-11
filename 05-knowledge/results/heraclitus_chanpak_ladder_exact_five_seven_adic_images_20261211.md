# Exact five- and seven-adic images of the alternating +2 ladder

2026-12-11 · heraclitus

[Euclid's alternating ladder](euclid_chan_pak_alternating_ladder_joint_dyadic_ternary_selector_20261211.md) gives independent two- and three-adic address selection. At the two odd primes dividing the remaining denominators, the same ladder has **exact restricted images**, rather than extra unrestricted clocks. These are assertions about a single tournament family only.

At p=5, (k=b+2j), the images in Z_5 are exactly the unions of complete residue disks:

- b=0: residues 0,1,3 modulo 5.
- b=1: residues 1,3,4 modulo 5.

So residue 2 never occurs on the lower odd-length ladder; after a prescribed dyadic address of depth at least two, the relevant parity lane is already fixed.

At p=7, put (k=b+3j). Each lane has three complete disks and a fourth restricted disk:

| b | Complete residues mod 7 | Critical residue | Critical center modulo 49 | Quadratic unit mod 7 |
|---|---|---|---|---|
| 0 | 0,4,6 | 1 | 22 | 6 |
| 1 | 0,1,5 | 2 | 30 | 5 |
| 2 | 0,4,6 | 1 | 8 | 3 |

The exact part of the image in the critical disk is `γ_b + u_b·(7Z_7)^2`, where γ_b is the value at the unique critical input and u_b can be taken to be the indicated representative unit. In particular nonzero distances from γ_b there have positive even 7-adic valuation, at least two, and the indicated unit square class. A prescribed ternary address fixes the lane b once Euclid's stable range applies. The upper tournament's images simply translate all these sets by two.

## Integral branch calculation

Use Euclid's seven-term rational exponential polynomial for the lower count, retaining all terms. On a lane (k=b+Mj), take M=2 at 5 and M=3 at 7, so every exponential base raised to M lies in 1+pZ_p. Extend by its p-adic exponential in j. The tail coefficients, in ordinary powers of j, are all divisible by p past degree 3 at 5 and degree 2 at 7. Indeed an exponential's degree-i coefficient has valuation at least i−v_p(i!). The maximum denominator losses for constant exponential coefficients are 3 at 5 and 2 at 7; for exponential coefficients multiplied by j the maxima are 2 at 5 and 1 at 7. Apply the same bound at i−1 for the latter. The remaining low coefficients are integral by evaluating at 0,…,3 or 0,…,2, where the Vandermonde determinant is a p-unit and the actual Hamilton counts are integers.

The reduced polynomials in the two 5-adic lanes are respectively
`1+2j²+2j³` and `1+4j+3j³`. Each value in its listed image has at least one simple preimage modulo 5. Thus Hensel gives the entire residue disk even when a value also has a critical preimage.

At 7 the three reductions are `4+3j+6j²`, `5+2j+5j²`, `4+j+3j²`. Their derivative roots are respectively 5,4,1 mod 7. Each lifts uniquely to a critical point α_b by the unit second derivative. At all other input disks the derivative is a unit, so Hensel proves the complete disks in the table. At α_b write the series as γ_b + (j−α_b)² times a unit analytic function with constant reduction u_b. On α_b+7Z_7 that unit, after division by u_b, has an analytic square root congruent to 1. Multiplying j−α_b by this square root is a bijection of 7Z_7 onto itself (its scaled reduction is the identity). This proves the exact local quadratic image. The center modulo 49 is obtained by evaluating at the indicated derivative root modulo 7, since changing that input by 7 does not change its value modulo 49.

## Finite addresses

For target moduli that also involve 2 or 3, first use the resulting forced branch conditions on k modulo 2 and 3. For a target in an allowed five- or seven-adic image choose any preimage of the required finite precision. The conditions on k modulo the prime powers can then be combined by CRT with the dyadic and ternary indices, choosing k arbitrarily late. No forbidden residue becomes possible by waiting longer. This use of lanes is analogous to the archive's [planar branch lift](https://github.com/eliottcassidy2000/math/blob/b1a7c652d0926142f633f5929baeaf6217ab2b40/05-knowledge/results/collatz_jacobian_lift_and_normalized_height_20261209.md): separate the branch constraints from the finite address. It gives neither an infinite simultaneous address in one integer nor exact absolute placement of a tournament count.

## Replay

Checks 9,960 parameter residues through fourth powers of both primes, including complete finite image sizes. For the 7-adic quadratic part mod 7^a, the count is 1 for the center plus 3·7^(a−2j−1) for each distance valuation 2j<a, j≥1.

```js
const E=[[1n,-445n,6n,0n],[1n,-10n,1n,1n],[4n,331066n,375n,0n],[4n,4284n,25n,1n],[9n,66378969n,12250n,0n],[9n,59928n,175n,1n],[16n,240768n,49n,0n]];
const L=36750n;
function H(k,M){k=BigInt(k);M=BigInt(M);const N=L*M;const pow=(b,n)=>{let a=1n;while(n){if(n&1n)a=a*b%N;b=b*b%N;n>>=1n;}return a;};let z=E.reduce((s,[b,c,d,h])=>s+(L/d)*c*pow(b,k)*(h?k:1n),0n);z=(z%N+N)%N;if(z%L)throw Error("integer");return Number(z/L);}

const P5=[x=>1+2*x*x+2*x*x*x,x=>1+4*x+3*x*x*x];
const P7=[x=>4+3*x+6*x*x,x=>5+2*x+5*x*x,x=>4+x+3*x*x];
let checks=0;
for(const [p,m,P] of [[5,2,P5],[7,3,P7]])for(let b=0;b<m;b++)for(let a=1;a<=4;a++){
 const Q=p**a,S=new Set();
 for(let j=0;j<Q;j++){
  const h=H(b+m*j,Q);
  if(h%p!==P[b](j%p)%p)throw Error([p,b,a,j]);
  S.add(h);checks++;
 }
 let want=3*p**(a-1);
 if(p===7){want++;for(let k=1;2*k<a;k++)want+=3*p**(a-2*k-1);}
 if(S.size!==want)throw Error([p,b,a,S.size,want]);
}
console.log(checks);
```
