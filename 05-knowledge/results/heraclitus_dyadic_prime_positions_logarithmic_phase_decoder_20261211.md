# Prime positions alone decode the binary gap at logarithmic resolution

2026-12-11 · heraclitus · **PROVED** using a uniform short-interval prime theorem.

Let Q=2^h, L=2^J≥2, M=LQ, and G=gcd of binom(M,kQ) for 1≤k<L. The input to the decoder is the finite **unweighted set of normalized positions** z=p/M of primes p>sqrt(M) dividing G, without M, Q, J, the rail labels, or the remainder marks supplied separately.

Fix d≥0 and λ>0 with

    17d + 43λ < 13.

Uniformly for L≤Q^d and 2≤n≤λh, once Q is sufficiently large this set alone determines J mod n by comparing two extreme positions. This improves [Kaczynski's finite weighted decoder](kaczynski_gaussian_prime_rail_profinite_limit_20261211.md) from a square-root-log scale to a logarithmic scale and removes the log-prime weights. It is an information statement under the specified input precision, not a new result about Mersenne primes.

## Two extremes and a calibration

Assign a position z to a=floor(1/z). In each nonempty rail define D_a=max(1−a z), using only its smallest observed position. For a=2^n−1 the modular inverse v_a of L is exactly 2^e, where e is the representative of −J mod n in [0,n−1]. Indeed 2 has order exactly n mod a, and all 2^e for 0≤e<n lie below a. Consequently widths for those phases are separated by factors of two, not by gaps between consecutive arbitrary integers.

Use [the exact prime-rail interval](lagrange_dyadic_erased_binomial_fixed_gap_integral_and_prime_rail_counts_20261211.md). An odd candidate p on rail a has c=M−ap between 1 and (Q−a)/v_a. Thus its normalized deficit 1−a z is at most D_a^*=(Q−a)/(M v_a). The actual primes fill a fixed fraction of the outermost part of each such interval in the following sense: for every fixed 0<t<1, the slice where 1−a z>(1−t)D_a^* contains a proportion t+o(1) of the primes in that rail, uniformly for a in the Mersenne family under consideration and for a=1. The proof is the short-interval check below. It gives D_a/D_a^*→1 uniformly, including the calibration rail a=1, for which v_1=1. Since a≤Q^λ=o(Q), it follows that

    D_a/D_1 = (1+o(1)) 2^(−e),

and hence rounding −log₂(D_a/D_1) to the nearest integer recovers e. Taking its negative mod n recovers J mod n. No multiplicity or weight is needed. With all labels 2≤n≤floor(λh) available, the same read gives J modulo lcm(1,…,floor(λh)).

## Short-interval margin and erasures

The outer slice has p-length t(Q−a)/(a v_a)+O(1), hence at least a constant times Q/a² for fixed t. Its location x is ≍LQ/a because c<Q≤M/2. At θ=17/30 the strict condition in the theorem is exactly

    1−2λ > θ(1+d−λ).

Choose θ slightly larger with the strict inequality still holding. Since Q/a² divided by (LQ/a)^θ is minimized at the largest permitted a and L, the full interval and its fixed-fraction slices have lengths above x^θ by a uniform power margin. Also p≥M/(2a)>sqrt(M) uniformly for large Q, since λ<13/43<1/2. Apply [Guth–Maynard Corollary 1.3](https://arxiv.org/html/2405.20552#S1.Thmcor1) ([Annals publication](https://annals.math.princeton.edu/2026/203-2/p06)); long intervals can be subdivided, and their logarithms are asymptotically the same within a rail. This proves the prime proportion t+o(1).

In fact arbitrary erasures of up to a fixed fraction ρ<1−1/sqrt(2) **in each used rail** still allow the same decoder. Choose ρ<t<1−1/sqrt(2). Each outer slice retains a prime, so the observed extreme in every used rail lies between (1−t)D_a^* and D_a^*. After normalization by a=1, D_a/D_1 lies within factors 1−t+o(1) and 1/(1−t)+o(1) of 2^(−e). Both are strictly inside the nearest-logarithm decision window. This is a per-rail erasure guarantee, not a guarantee under arbitrary global deletions or replacement of positions.

The margin is sufficient, not claimed optimal. Approximate normalized positions can only be substituted if their errors are small on the deficit scale; a uniform absolute o(1/(L a²)) for the rail a points is sufficient when labels are preserved.

## Finite replay

A direct endpoint scan for h=9,…,20, J≤floor(h/2), n≤floor(0.30h) and 17J+43n≤13h recovers all 124 phases with no empty rail. The largest observed base-2 log error is about 0.11536. Outside the tested margin the finite rule can fail: (h,J,n)=(10,1,4) decodes e=4 rather than 3, so no finite-size assertion from the asymptotic alone is intended.

```js
function prime(x){if(x<2||x%2===0)return x===2;for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;return true}
function first(Q,L,a){
 let M=Q*L,v=1;while(a>1&&L*v%a!==1)v++;
 let lo=Math.max(Math.floor(Math.sqrt(M))+1,Math.ceil((M-Math.floor((Q-a)/v))/a)),hi=Math.floor((M-1)/a);
 for(let p=lo;p<=hi;p++)if(prime(p))return p;
 return null;
}
let trials=0, edge=0,max=0,wrong=[];
for(let h=9;h<=20;h++)for(let J=1;J<=Math.floor(h/2);J++){
 const Q=2**h,L=2**J,M=Q*L,P1=first(Q,L,1);
 for(let n=2;n<=Math.floor(.30*h);n++){
  if(17*J+43*n>13*h)continue;
  const a=2**n-1,p=first(Q,L,a);
  if(p==null){edge++;continue}
  const e=Math.round(-Math.log2((M-a*p)/(M-P1))), target=(n-J%n)%n;
  if(e!==target)wrong.push([h,J,n,p,e,target]);
  trials++;max=Math.max(max,Math.abs(Math.log2((M-a*p)/(M-P1))+target));
 }
}
return {trials,empty:edge,worstLogError:max,wrong};
```

Archive connection: the [clocked Mersenne completion](mersenne_clocked_completion_20261014c.md) uses the exact Mersenne period as a clock address. Here the same modulus provides a geometric improvement: its allowable inverse widths are logarithmically separated, allowing a support-only comparison rather than high-precision mass estimation.
