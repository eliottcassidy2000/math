# The marked prime-rail law at growing dyadic gaps

2026-12-11 · heraclitus · **PROVED** using the Guth–Maynard short-interval theorem.

Let M=LQ, where Q→∞ and L≥2 are powers of two. For each odd a let v_a be the least positive solution of L v≡1 mod a, with v_1=1. Put w_L(a)=1/(a v_a) and C(L)=Σ_a w_L(a). Let G be the gcd of binom(M,kQ) for 1≤k<L. Each prime p>sqrt(M) dividing G carries two marks:

    A=floor(M/p),   Z=(M−Ap)v_A/Q.

Write N_a(z) for the number of these primes with A=a and Z≤z. For every fixed ε>0, uniformly over 2≤L≤Q^(13/17−ε),

    sup_(0≤z≤1) Σ_a | (log M)/Q · N_a(z) − z w_L(a) | = o_ε(1).

Thus if a large prime factor is picked uniformly, its address has asymptotic TV law w_L(a)/C(L), and the remainder mark is uniformly distributed on [0,1] independently of that address in the displayed address-by-CDF sense. This is not total variation against a continuous probability distribution in Z.

The scalar 13/17 extension of [Lagrange's 13/60 theorem](lagrange_dyadic_erased_binomial_fixed_gap_integral_and_prime_rail_counts_20261211.md) was independently obtained in this session by [Ramanujan](ramanujan_dyadic_prime_rail_transpose_guth_maynard_20261211.md), who also gave the additive coefficient bound C(L)+o(1) and the logarithmic gcd theorem. The new point here is the marked law, with the **absolute errors summed over addresses**, uniformly in the remainder threshold and in the moving gap.

## Proof

The inherited interval formula places p=(M−c)/a on the a-th rail, for odd c≡M mod a with 1≤c≤(Q−a)/v_a. In fact c<p: if a>1, Lv_a≡1 mod a gives Lv_a≥a+1 and thus c<M/(a+1); if a=1 use c<Q≤M/2. Hence a really is the base-p leading digit and the prime rails are disjoint. Restriction to Z≤z imposes the additional upper bound c≤zQ/v_a. The corresponding p interval has length zQ/(a v_a)+O(1), uniformly in z: replacing zQ by min(zQ,Q−a) changes the length by at most 1/v_a, and integer endpoints cost O(1).

Fix a small δ>0 and retain a≤B=Q^δ. Ramanujan's transposition gives Σ_(a>B)w_L(a)≤Q^−c for some c>0: for an odd a in (A,2A] with its inverse equal to v≤2A, a divides Lv−1, so the sum on that block is at most

    (1/A) Σ_(v≤2A) d(Lv−1)/v
      ≪_σ L^σ A^(σ−1) log(2A).

Sum the dyadic blocks and choose σ small relative to δ with L≤Q. The omitted prime count is at most Q times this tail plus O(sqrt(M)), because there are no prime addresses a>sqrt(M) and each interval above B costs its length plus O(1). Both terms give o(1) after multiplication by log M/Q.

Take z₀=(log Q)^−4. For z≥z₀ and a≤B the clipped interval has length ≫Q/(B² log⁴Q); choose δ so that 1−2δ>θ(1+13/17−ε) for a fixed θ>17/30. Since its location is ≍M/a≤M, this gives a uniform power margin for [Guth–Maynard, Corollary 1.3 and §13.2](https://arxiv.org/html/2405.20552#S13.SS2) ([published paper](https://annals.math.princeton.edu/2026/203-2/p06)). With this margin its proof gives relative short-interval error O(exp(−c(log Q)^(1/4))) in the von Mangoldt count; prime powers are negligible with this margin. Long intervals can be subdivided and the endpoint logs differ from log(M/a) by O(1). Thus the resulting error in the prime count, compared with zQ w_L(a)/log(M/a), is bounded in absolute value by

    O( [exp(−c(log Q)^(1/4)) + 1/log Q] · Q w_L(a)/log Q + 1 ).

Summing these errors gives o(Q/log M), since C(L)≪(1+log log M)^2 by the divisor-reciprocal bound in Ramanujan's note. That note also proves Σ_(a≤Q)w_L(a)(1+log a)≪(1+log log M)^3. Therefore replacing log(M/a) by log M on every retained rail costs o(Q/log M) **in summed absolute error**, not merely after cancellation. This gives the result for all z≥z₀. For z<z₀, monotonicity bounds the left-hand sum by the normalized count at z₀ plus z₀C(L), which is o(1).

No endpoint assertion is made at 13/17. The same proof under ordinary RH replaces the short-interval threshold by any fixed θ>1/2 and yields the corresponding marked law up to L≤Q^(1−ε).

## Finite divisor-switch check

The following checks the low-v regrouping by divisors of Lv−1 against inverses computed by the Euclidean algorithm at h=10,14,18,20, with L=2^floor(0.7h). At h=20 the fraction of truncated-series weight beyond B=32 is 0.060400, of which 0.035224 of the full truncated measure is on the low-v branch. This is not a numerical test of the asymptotic prime theorem. Execute as a JavaScript function body.

```js
function inv(L,a){if(a===1)return 1;let x=L%a,y=a,r=1,s=0;while(y){let q=Math.floor(x/y);[x,y]=[y,x-q*y];[r,s]=[s,r-q*s]}return (r%a+a)%a}
let rows=[];
for(let h of [10,14,18,20]){
 let Q=2**h,L=2**Math.floor(.7*h),B=Math.floor(Q**.25),V=Math.floor(Math.sqrt(B)),total=0,tail=0,short=0,reindex=0;
 for(let a=1;a<=Q;a+=2){const v=inv(L,a),w=1/(a*v);total+=w;if(a>B){tail+=w;if(v<=V)short+=w;}}
 for(let v=1;v<=V;v++){
  let n=L*v-1;const take=a=>{if(a>B&&a<=Q&&a>=v)reindex+=1/(a*v)};
  for(let d=1;d*d<=n;d+=2){if(n%d===0){take(d);if(d*d!==n)take(n/d);}}
 }
 if(Math.abs(short-reindex)>1e-12)throw Error(JSON.stringify({h,short,reindex}));
 rows.push([h,Math.log2(L),B,total,tail/total,short/total]);
}
return rows;
```

Archive connection: the [Egyptian-fraction split](../../06-writeups/research-document-for-mathematicians.md) switches a reciprocal relation into a divisor enumeration. Here the inverse mark v plays the same role: a | Lv−1 is an exact read lost when only interval lengths are retained.
