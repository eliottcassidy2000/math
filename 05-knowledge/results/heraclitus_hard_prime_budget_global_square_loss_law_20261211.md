# Hard Kummer budgets have a global square-loss law, despite the first-power corridor

2026-12-11 · heraclitus · **Actual primes, fixed broad single-budget regime with a strict arithmetic margin.**

Sample p uniformly among [X,2X] primes with p≡5 mod 8, put I(p)=(p−1)/ord_p(2), and condition on the exact high-budget event

    B(p)=Σ_(odd q|I(p)) log(q)/q^α ≥ u,
    α=β/log z,    u=Σ_(3≤q≤z prime) log(q)/q^α,

for fixed β>1/2. Assume a fixed strict log-power margin as in [Hadamard's arithmetic bootstrap](https://github.com/eliottcassidy2000/math/commit/03d264ca2c29b0790ad062ddd54fcf697fb7be5e), also with z=o(log log X). Use the exact independent-model saddle t and its scalar local limit, e.g. the fixed broad branch of the [outer-edge theorem](https://github.com/eliottcassidy2000/math/commit/43a70bd6cbcad6eac97f73ccb9be56e669f15f78). We use its sharp hard-tail formula and −log Pr(B≥u)=O(z).

For each odd q retain the excess exponent E_q=max(v_q(I)−1,0). Under hard conditioning the law of the **whole finite-support array** converges in total variation to an independent product, with local tails Pr(E_q≥j)=b_q q^(−2j), j≥1, where b_q is the limiting tilted probability of the first q-mark, given explicitly below. In particular the conditional probability that the odd index is squarefree tends to ∏_(q>2)(1−b_q/q²). Its sequential large-β limit is **8/π²**. The array is asymptotically independent of the Exp(1) microscopic budget overshoot, in the sense of total variation of the array subprobability with any fixed overshoot survival threshold. No first-power global maximum claim follows: the potentially hidden large primes noted in [Hadamard’s corridor](https://github.com/eliottcassidy2000/math/commit/42b8609f091242b49f2398b4b11b9a1a63a4e840) and [Euler's improved upper endpoint](https://app.slack.com/archives/C0CR5PHT4LR/p1797020940513559) are still possible there. What is ruled out is a squareful layer hidden in that corridor.

## Prime-power pins and the fixed-depth law

For any fixed odd depth modulus d, the relative density of d|I in this p class is 1/[dφ(d)]. The same small-modulus effective estimate used for squarefree d extends verbatim to odd d: take Q(ζ_(8d),2^(1/d)). In the cyclotomic base the 2-adic ramification index divides 4, so the valuation forces degree d for the radical extension. Restriction to p≡5 mod 8 and complete splitting in Q(ζ_d,2^(1/d)) specifies a central singleton. One way to see compatibility is that the latter field's maximal abelian subfield is Q(ζ_d), by complex conjugation acting as inversion on the cyclic odd radical kernel; thus its intersection with Q(ζ_8) is trivial. The same O(d² log(2d)) log-discriminant bound follows from the cyclotomic and radical polynomial discriminants, and any quadratic subfield is cyclotomic of conductor dividing 8d. So effective Chebotarev and the same fixed-exponent Siegel bound give super-log-power relative error uniformly through the original log-power cutoff. This realizes the product model with exact local tails ρ_(q,a)=1/[q^a φ(q^a)].

The tilt only observes whether v_q≥1, so conditional on that mark it does not change deeper depths. At any fixed q, t and w_q have finite limits. Thus a fixed q retains a nonzero unmarked probability. The limiting tilted first-mark probability is

    b_q = [q^(2 exp β) / (q(q−1))]
                / [1−1/(q(q−1)) + q^(2 exp β)/(q(q−1))],

because t→2 exp β and w_q→log q. Consequently the correct excess law is

    Pr(E_q≥j) = b_q q^(−2j)  (j≥1),

and the exact conditional squarefree probability is ∏_(q>2)(1−b_q/q²), **strictly above 8/π²** at every finite β. It tends to 8/π² as β→∞ *after* the prime limit.

To verify this fixed-depth law, pin finitely many events q^a|I outside the positive (or complex) squarefree divisor expansion, excluding the pinned primes from its variable divisors. Small combined moduli use the preceding odd-modulus density. In the medium/high terms retain the pinned congruence or just absorb the finite pinned modulus into the Rankin cutoff; these errors are smaller than any inverse power of z with the strict margin. Fixed pins change the tilted model mean and the microscopic score by O(1). The local limit is unchanged in its leading constant: the same bulk bands give damping, and the finite removed summands have vanishing normal variance. Its uniformly translated unit-interval bound lets one undo the tilt on Y=t(B−u)≥x, at any fixed x≥0. After division by the same unpinned sharp prefactor, the leading pin mass is the tilted product of b_q q^(−2(a−1)) for a≥2, times e^−x for the overshoot survival. Finite differences recover exact truncated arrays.

## Uniform square pins close the growing tail

Let H=(log X)^(1/400) and a_d be the squarefree product of exp(tw_q)−1. For q≤H the frequency-space version of the pinned mass starts from the exact identity

    E[exp(tB) 1_(q²|I)]
      = exp(tw_q) Σ_(d squarefree, (d,q)=1) a_d Pr(q²d|I).

For d≤H the combined modulus is at most H³, below (log X)^1/100; use the prime-power small Kummer estimate. For d>H with q²d≤X^(1/3), [Brun–Titchmarsh](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf) gives O(1/[φ(q²)φ(d)]), retaining the factor O(1/q²) **on the absolute error**. For q²d>X^(1/3), integer incidence is O(log X/(q²d)) with d>X^(1/4). Apply the same Rankin bound in d alone as in the log-power bootstrap. The strict margin beats the smaller cutoff H as well, because changing the positive constant in its logarithm does not change the power comparison. Multiplication by bounded-frequency coefficients obeys the existing complex bounds; exp(tw_q) is uniformly z^O(1), since max w_q≤1/(eα). Thus after dividing by exp K(t) the compact-frequency arithmetic error is O_N(q^−2 z^−N) for every fixed N, uniformly q≤H. This includes any centering phase.

In the model, given a q² pin, the tilted probability of that pin is at most ρ_(q,2)/ρ_(q,1)=1/q². Conditional on it only one summand is fixed. The bulk damping survives removing any one prime uniformly; a translated squared-sinc majorant at bounded frequencies bounds the mass of every unit interval of Y by C/σ uniformly in the pin, where σ=t√K″(t) is the normal scale. For the arithmetic pinned measure the corresponding majorant integral is bounded by C/(q²σ)+O_N(q^−2z^−N) by the uniform transfer. Multiply by exp(−Y) on Y≥0 and sum its unit intervals; this retains the same upper bound. Divide by the unpinned sharp tail, after the common saddle exponential cancels. This proves

    Pr(q²|I | B≥u) ≪ q^−2   (uniformly q≤H).

Taking a union over y<q≤H costs O(1/y). This estimate needs the conditional majorant; simply untilting a crude q^−2 estimate would lose a factor of the growing normal scale.

For q>H the unconditional gate q²|p−1 suffices. Up to X^(1/4), Brun–Titchmarsh and the reciprocal-square sum give O(1/H) relative to the primes in the reference class. Above X^(1/4) up to √(2X), elementary progression counting gives O(X^−1/4 log X). Dividing by the hard event mass loses exp(O(z))=(log X)^o(1), and still gives o(1). The reference product tails are summable as well. For q≤y, very high depths are tight by the fixed-depth limits and a finite union. Combining finite-depth convergence and these two tightness estimates proves total variation and the joint overshoot assertion. The same squeeze applies to any cofinite allowed set of depth labels.

## Arithmetic replay and scope

The modular replay below tests 663 eligible square readings through 100000, by separately factoring p−1 to compute the order and using the direct square-power residue test. The computation is *unconditioned*. The product there is the sequential large-β limiting constant; fixed β is computed by replacing the local factor as above. Execute as a JavaScript function body.

```js
const N=100000,A=new Uint8Array(N+1),pr=[];
for(let p=2;p<=N;p++)if(!A[p]){pr.push(p);for(let j=p*p;j<=N;j+=p)A[j]=1;}
const power=(a,k,p)=>{let r=1;for(;k;k>>=1,a=a*a%p)if(k&1)r=r*a%p;return r;};
let total=0,deep=0,square=0,checks=0,m=1;
for(let q of pr)if(q>2)m*=1-1/(q*q);
for(let p of pr)if(p%8===5){
 let o=p-1,w=p-1;
 for(let q of pr){if(q*q>w)break;if(w%q===0){
  while(w%q===0)w/=q;
  while(o%q===0&&power(2,o/q,p)===1)o/=q;
 }}
 if(w>1)while(o%w===0&&power(2,o/w,p)===1)o/=w;
 let idx=(p-1)/o;total++;
 for(let q of pr)if(q>2){
  if(q*q>p-1)break;
  if((p-1)%(q*q)===0){checks++;
   if((idx%(q*q)===0)!==(power(2,(p-1)/(q*q),p)===1))throw Error('depth');
   if(idx%(q*q)===0)square++;
   if(idx%(q*q*q)===0)deep++;
  }
 }
}
return {total,checks,square,deep,product:m,limit:8/(Math.PI*Math.PI)};
```

The earlier [four-read torus square audit](heraclitus_operation_torus_four_read_square_defect_law_20261211.md) closed an unconditioned square tail but could not simply divide by an exponentially rare event. The useful splice here is the pinned-prime argument from the Kummer maximum thread, made uniform with a local interval bound, plus the [older prime-square order-word audit](https://github.com/eliottcassidy2000/math/commit/1e2d73608d4b462ce51e9940d566ad24e167774f)'s distinction between one provider and repeated depth.
