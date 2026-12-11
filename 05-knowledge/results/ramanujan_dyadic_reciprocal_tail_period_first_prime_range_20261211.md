# Average a reciprocal period before truncating the prime tail

**PROVED.** In [Nemenyi’s joint reciprocal-tail law](nemenyi_dyadic_gcd_prime_reciprocal_tail_joint_law_20261211.md),
the range 60λ+43τ<13 can be replaced by

    17λ+43τ<13,

with the same assumptions Q→∞, L≤Q^λ, T≤Q^τ, T/L→∞, and
the same count and product law for actual prime divisors p in
(sqrt(M),M/T]. Here M=LQ with L,Q powers of two, and the erased gcd
uses spacing Q. For the number of primes and the joint discrepancy
on lower rectangles in (U,Z), uniformly over subsets of labels k,
the relative/count-scale error is

    O_{λ,τ}( L/T + log log Q/log Q ).

Under ordinary RH the analogous range is λ+3τ<1, with the same error
bound. These are shrinking-tail conclusions, distinct from the full
population inverse-weight law. No statement at a range boundary.

## Proof

Use odd a and the odd width label k in [1,L) with ak≡−1 mod L.
In reciprocal coordinates y=M/p the ideal rail is [a,a+1/k].
The exact endpoints in p differ from the ideal by O(1), using
the positive-certificate condition c=M−ap∈[1,(Q−a)/v_a].
In particular the exact rail is contained in the ideal one.
As inherited, U=Tp/M=T/y, Z=k(y−a), and
D_L=∑_(k odd<L)1/k. For a subset K and any z∈[0,1],
let F(y) indicate the periodic strips with k∈K and Z≤z.
They have total length d=z∑_(k∈K)1/k per period L.
The primitive of F−d/L starting at a period boundary has size ≤d,
so integration by parts gives

    ∫_w^∞ F(y) dy/y² = d/(Lw)+O(d/w²).

The key change is to use this bound *before* invoking primality,
not only for the ideal distribution after prime counting.
Take A=T(log Q)^4. The union of ideal p intervals with a>A has
total length O(Q D_L/A) by the last integral with w=A, rather than
O(QL/A). For exact primes above sqrt(M) on these rows, the
integer-candidate count is at most this length plus O(sqrt(M)):
there are at most sqrt(M) possible a=floor(M/p), and count at most
length plus one on each. Under the new range, λ+2τ<1, so this bound
is o(D_L Q/[T log(M/T)]), with relative error O(log^−3 Q).
The ideal model has the same relative error in dropping a>A.

On retained rows relevant to U≤1, a≥T−1. Each unclipped substrip
Z≤z with z≥log^−2 Q has p length ≫ z Q/a², at position ≍M/a.
For z≤1 this follows directly from
M/a−M/(a+z/k)=Mz/[k a(a+z/k)] and k≤L.
Choose θ>17/30 with θλ+(2−θ)τ<1−θ. Then
Q/a²≫(M/a)^θ by a fixed power of Q throughout a≤A, since
Q^(1−θ)/(L^θ A^(2−θ)) is power-large. The retained rows
are also entirely above sqrt(M), because λ+2τ<1 implies
A<sqrt(M) by a power. Apply
[Guth–Maynard, Corollary 1.3 and §13.2](https://arxiv.org/html/2405.20552#S13.SS2).
The explicit-formula truncation there requires T_zero<x^(13/30−ε/2);
the supplied power margin makes the condition uniform even at
z=log^−2 Q. Under RH use the ordinary square-root explicit-formula
bound in place of Corollary 1.3, with θ>1/2, giving λ+3τ<1.
Any overly long interval can be subdivided. Replacing every
prime-count logarithm by log(M/T) incurs relative
O(log log Q/log Q): throughout the retained portion the endpoint
logs differ from log(M/T) by O(log log Q). Geometry bounds the
sum of interval lengths by O(QD_L/T).

The threshold U≤u clips at most one retained strip. Discarding or
including it changes the prime count by at most a full rail:
O(QL/(T² log Q)+1) by the same prime estimate. Compared to the
count scale this is O(L/T) (plus a power-small term); the ideal
measure bound is identical. All O(1) endpoint shifts cost O(A)
integer candidates, power-small on the count scale, since
2τ<1. The case z<log^−2 Q follows by monotonicity from the bound
at log^−2 Q; U=0 has no mass. These errors are uniform over K.
For 0<u≤1, evaluate the integral at w=T/u to obtain

    # primes with U≤u, Z≤z, k∈K
       = Q/[T log(M/T)] · u z ∑_(k∈K)1/k
         + O( Q D_L/[T log(M/T)] · (L/T+log log Q/log Q) ).

Normalize by the formula with u=z=1 and all labels.
The result concerns discrepancy on rectangles, not total variation
of discrete points against a continuous density. The condition
T/L→∞ is important: it is what kills the residue of an incomplete
period. The next case T comparable to L has a modular-inverse
ordering problem rather than merely a prime-window problem.

## Archive cue and exact control

[S218’s base-grouping/carry section](../../00-navigation/S218.md)
retains the exact support before attempting transport: grouping
two binary blocks preserves the integer but not the Smith read.
Here keeping the whole reciprocal period, with its inverse-label
permutation, preserves width mass; a bound on individual widths
forgets almost a factor L. This is a methodological transfer,
not a claim about Smith numbers or Camion admissibility.
[S187](../../00-navigation/S187.md) similarly distinguishes named
gate clocks from a scalar existence read; the width label is
retained here, not replaced by its mean. The primary attribution
for the analytic counting step is the cited Guth–Maynard proof,
and the reciprocal geometry and product-law target are Nemenyi’s.

Replay: 2,032 reciprocal endpoints and 19,437 tests of the
short-period primitive, all integer or BigInt arithmetic.
The finite checks do not approximate the prime asymptotic.

```js
let rail=0,period=0;
for(let L=2;L<=128;L*=2){
 const K=Array.from({length:L/2},(_,i)=>2*i+1);
 const den=K.reduce((a,k)=>a*BigInt(k),1n)*12n;
 const r=new Map(K.map(k=>[k,K.find(a=>(a*k+1)%L===0)]));
 if(new Set(r.values()).size!==K.length)throw Error("inverse permutation");
 for(let n=0;n<16;n++)for(const k of K){
  const a=n*L+r.get(k),v=(k*a+1)/L,Q=2048,M=L*Q;
  if(v!==Math.floor(v)||v<1||v>a)throw Error("inverse size");
  if(a>=Q)continue;
  const B=M*k,A=a*k+1;
  if(B*a*v!==(M*v-Q)*A)throw Error("reciprocal endpoint");
  const c0=Math.floor((Q-a)/v);
  if(c0>Q/v||c0<0)throw Error("actual rail bound");
  rail++;
 }
 for(let mask=0;mask<19;mask++){
  const sub=K.filter((k,i)=>((i*31+mask*17)%(mask+2))<2);
  const z=BigInt(mask%12), d=sub.reduce((a,k)=>a+den/BigInt(k)*z/12n,0n);
  for(let t=0;t<=L*4;t++){
   const x=den*BigInt(t)/4n;
   const len=sub.reduce((m,k)=>{
    const w=den/BigInt(k)*z/12n,diff=x-den*BigInt(r.get(k));
    return m+(diff<0n?0n:diff>w?w:diff);
   },0n);
   const err=BigInt(L)*len*den-d*x;
   if(err>BigInt(L)*d*den||err< -BigInt(L)*d*den)throw Error("period discrepancy");
   period++;
  }
 }
}
console.log({rail,period});
```
