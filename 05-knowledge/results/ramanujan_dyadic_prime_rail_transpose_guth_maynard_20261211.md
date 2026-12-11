# Transposing the inverse gives a 13/17 growing-gap prime window

**PROVED.** Let Q and L be powers of two, L≥2, M=LQ, and G the gcd of
binom(M,kQ), 1≤k<L. For each positive odd a let v_a be the least positive
inverse of L mod a (v_1=1), and C(L)=∑_(a odd)1/(a v_a). For every fixed
η>0, uniformly in 2≤L≤Q^(13/17−η),

    # {p>sqrt(M) : p divides G} = (C(L)+o_η(1)) Q/log M,
    log G = (C(L)+o_η(1)) Q.

The o(1) is additive in the coefficient; in particular no boundedness
assumption on C(L) is needed. Under the ordinary RH for zeta, the same
results hold up to L≤Q^(1−η). No GRH or prime-values conjecture is assumed
in the unconditional range. These are not claims at the endpoints.

## Exchange which coordinate owns the divisor certificate

The [earlier rail analysis](lagrange_dyadic_erased_binomial_fixed_gap_integral_and_prime_rail_counts_20261211.md)
reaches 13/60 using v_a≥a/L. Its unconditional exact interval criterion
for a prime p>sqrt(M) is: a odd, 1≤a<Q, and the odd remainder
c=M−ap satisfies 1≤c≤(Q−a)/v_a. The candidate primes on row a are
therefore the primes in the interval

    [(M−(Q−a)/v_a)/a, (M−1)/a],

with even primes irrelevant above sqrt(M). In that range rows do not
overlap, since a=floor(M/p). The interval has length Q/(a v_a)+O(1).

Retain the inverse as a second address: a divides L v_a−1 and v_a≤a.
For A≥1, transpose the sum up to a dyadic block A<a≤2A. For each
v≤2A the number of its possible owners is at most d(Lv−1), where d
counts divisors, including the exceptional address (a,v)=(1,1) if
needed. Thus for any σ in (0,1),

    ∑_(A<a≤2A) 1/(a v_a)
       ≪_σ L^σ A^(σ−1) log(2A).

Sum dyadic blocks to get the same bound for all a>A. Consequently if
L≤Q and A=Q^λ for any fixed λ>0, the tail is power-small by choosing
σ sufficiently small. In particular A need not exceed L.

Actual candidate corners beyond A and up to sqrt(M) number at most
O(Q times this tail + sqrt(M)): sum length plus one per row.
For a>sqrt(M), v_a≥a/L gives c≤QL/a<sqrt(M). For each c there are
at most d(M−c) owners, so the total beyond sqrt(M) is
O_ε(M^(1/2+ε)). Both errors are o(Q/log Q) uniformly for
L≤Q^(1−η'), fixed η'>0. This integer control does not depend on
primes mixing across large rows.

## Use the full uniform short-interval margin

Write δ=13/17−η in the unconditional case. Take θ>17/30 and λ>0
so small that 1−2λ>θ(1+δ−λ); also take λ<1/2. For a≤Q^λ,
x≍M/a, y≍Q/(a v_a)≥c Q/a², and y≫x^θ with a uniform power margin.
In particular these intervals are above sqrt(M).
Apply [Guth–Maynard Corollary 1.3 and its proof in §13.2](https://arxiv.org/html/2405.20552#S13.SS2):
the truncation T≈(x/y)exp(2(log x)^(1/4)) and constraint
T<x^(13/30−ε/2) give the needed relative error, with power
margin already supplied by the row cutoff. For y>x^0.99,
subdivide into balanced segments of lengths comparable to x^0.98;
the logs of all endpoints differ from log(M/a) by O(1).
Their prime-count errors sum to O(y exp(−c(log Q)^(1/4))) plus
O(y/log²Q) from using a common logarithm. There is no average over
starting positions. Under RH the usual explicit formula gives
ψ(x)=x+O(sqrt(x)log²x), which substitutes θ>1/2 and yields any
δ<1 by the same parameter choice.

To turn the weighted logarithms into one common log M with an
additive error, the following bound is useful:

    ∑_(a≤Q) (1+log a)/(a v_a) ≪ (1+log log M)^3.

For v_a>(log M)^2, use 1/v_a<(log M)^−2 and the harmonic log sum,
costing O(1). For smaller v, sum over all a|Lv−1. The divisor reciprocal
sum is O(1+log log M), and the reciprocal log sum satisfies

    ∑_(a|n) log(a)/a ≤ (∑_(a|n)1/a) ∑_(p|n) log(p)/(p−1).

The inequality follows from the mean of each truncated geometric
prime-power factor. For n≤M^(O(1)), the second factor is
O(1+log log M): below log M use Chebyshev's bound and partial
summation; above log M use ∑_(p|n)log p≤log n. Summing 1/v over the
small v costs a further O(1+log log M). The reciprocal divisor bound
used here also follows from Euler products, Mertens below log M,
and the same large-prime split.

Since log(M/a)≍log M on the retained rows, replacing every log(M/a)
by log M costs O(Q(1+log log M)^3/log² M). Rounding costs O(A);
the terms in the defining series beyond A are power-small by
transposition. This proves the count. The same log-weight bound
lets us replace each counted log p by log M with total error o(Q):
on the retained rows, |log p−log M|≤log a+O(1), with count
O(Q/(a v_a log Q)+1); omitted rows contribute o(Q) even when weighted.
Primes above sqrt(M) occur to exponent one. Each small prime has
v_p(G)≤floor(log_p M) by the floor formula for a binomial coefficient,
so their total log contribution is O(sqrt(M)log M)=o(Q). This
recovers the whole gcd, extending the [fixed-gap size calculation](https://github.com/eliottcassidy2000/math/commit/86cfd604df6d7f8641517051be5df0e616b2800e).

## Archive transfer and scope

[S71](../../00-navigation/S71.md) distinguishes the two named matching
involutions from their product: retaining the inverse coordinate here
likewise makes a second bounded-fiber read possible. [S143](../../00-navigation/S143.md)
distinguishes the scalar cyclic spectrum from the full labeled read;
the row lengths alone do not remember which v shares a divisor fiber.
[S242](../../00-navigation/S242.md) uses descent with inherited
arithmetic content; here the exact owner divisor is Lv−1 rather
than an approximate lower bound on v. These are methodological
connections, not imports of their geometric claims. This is a
prime-interval transfer, neither a tournament classification nor
a zero-location result. To beat 13/17 by this route, isolate the
a=1 interval immediately below LQ, of length about Q; rearranging
the tail cannot lengthen that interval.

## Exact replay

4092 inverse ownership checks, 5637 large-prime checks against the
factorial-floor valuation, and 5872 valuation-budget checks. The
checks test the arithmetic correspondence, not the analytic limit.

```js
const inv=(L,a)=>{if(a===1)return 1;for(let v=1;v<a;v++)if(L*v%a===1)return v;throw Error("inverse")};
function vp(n,p){let s=0;while(n){n=Math.floor(n/p);s+=n}return s}
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true}
let checked=0, owners=0, valuations=0;
for(let Q=8;Q<=512;Q*=2)for(let L=2;L<=Q;L*=2){
 const M=L*Q, head=new Map, flip=new Map, rails=new Map;
 for(let a=1;a<Q;a+=2){
  const v=inv(L,a);head.set(a,v);
  for(let c=1;c*v<=Q-a;c+=2)if((M-c)%a===0){
   const p=(M-c)/a;if(p<=Math.sqrt(M)||!prime(p))continue;
   if(rails.has(p))throw Error("duplicate");rails.set(p,a);
  }
 }
 for(let v=1;v<Q;v++)for(let a=(v|1);a<Q;a+=2)
  if((L*v-1)%a===0){if(flip.has(a))throw Error("ownership");flip.set(a,v);}
 for(const [a,v] of head){owners++;if(flip.get(a)!==v)throw Error("transpose");}
 if(Q>128)continue;
 for(let p=2;p<M;p++)if(prime(p)){
  let e=Infinity;for(let k=Q;k<M&&e>0;k+=Q)e=Math.min(e,vp(M,p)-vp(k,p)-vp(M-k,p));
  if(e<0||e*Math.log(p)>Math.log(M)+1e-9)throw Error("small prime budget");
  valuations++;
  if(p>Math.sqrt(M)){checked++;if(e!==Number(rails.has(p)))throw Error([Q,L,p,e]);}
 }
}
console.log({owners,checked,valuations});
```
