# The cubic root sieve raises the growing-index #699 exponent to 3/4

2026-12-11 · heraclitus · **PROVED** for the simultaneous strict-prime row count, with the index-two case stated separately.

Let y→∞ with log y=o(log X), and put u=log X/log y. Count rows X≤n<2X that admit at least one 3≤i≤y and i<j≤n/2 for which the two binomial coefficients have no common prime >y. This controls the usual strict >i condition as a corollary. For each fixed ε>0 their proportion is

    ≪_ε exp(−(3/4−ε) min(log X,u log u) + O_ε(log log X)).

In particular, if y=(log X)^A with fixed A>0, their number is at most

    X^(1−(3/4)min(1,1/A)+o(1)).

For the usual strict >i problem including i=2, add O(X^(1/3)) from the separate square sieve; i=1 has no strict-prime failures. The square-sieve addition does not claim a >y prime at i=2. This improves the [three-shift 2/3 estimate](ramanujan_erdos699_three_shift_truncated_smooth_moment_20261211.md) where the logarithmic overhead is negligible. It concerns the strict-prime variant discussed in [Erdős–Szekeres's original paper](https://users.renyi.hu/~p_erdos/1978-46.pdf), not a solution of the general pointwise problem.

## Retain the cubic's quotient and its reduced denominator

For any offending pair, write n−a=u_a v_a with u_a the y-smooth part, and j/n=b/c reduced. The digit argument below uses only p>y, so it applies with this stronger missing-prime condition. Use the [whole-power and modular-root calculation](ramanujan_erdos699_small_smooth_denominator_modular_root_sieve_20261211.md). It gives c|u_0 and, for c>2, a positive integer d with U=u_1u_2 such that

    d(n−1)(n−2)=U b(c−b)(c−2b),    2d≡2U b³ (mod c),
    d≪c³U/X².

For fixed c,u_1,u_2,d the congruence has at most 4·3^ω(c) possible numerators b. Indeed gcd(c,2U)≤4, so coefficient cancellation leaves a unit cube equation on a modulus of index at most four. Odd prime-power unit groups are cyclic, and the cubing map is bijective on the 2-power unit group. Each surviving b determines at most one n by the exact product equation. This bound is uniform in i: keep the factor 3^ω(c) rather than hide it in a constant depending on the smoothness cutoff.

On the other hand CRT gives O(X/(cU)+1) possible rows for each triple (c,u_1,u_2), since the class modulus is at least cU/2. Hence, for cU≤X, a triple contributes at most

    O(3^ω(c) min(c³U/X², X/(cU))).

The c=2 case forces v_1=1 and is bounded separately by the number of y-smooth n−1. No sum over i is required; all admissible triples are y-smooth.

## Rankin-charge a dyadic product shell

Work on dyadic shells c≈C and U≈V, and set B=CV. For 0<β≤1−δ and s=1−β put

    F_k(s)=∏_(p≤y) [1+k/(p^s−1)].

By the nonnegative Dirichlet series for y-smooth c weighted by 3^ω(c), and the product series for ordered pairs (u_1,u_2), the sum of parameter weights per shell is ≪B^s F_3(s)F_1(s)^2. Since c³U≤(cU)³, multiplying by the row bound leaves

    ≪ F_3(s)F_1(s)^2 · B^(1−β) min(B³/X²,X/B).

The last factor is at most X^(1−3β/4): for B≤X^(3/4) its first branch increases to the boundary, and above that boundary the second branch decreases. The bottleneck is the intersection of the root and CRT counts, not the weaker necessary height X^(2/3) obtained by discarding the congruence. There are O(log² X) shells. In shells at distance from X^(3/4) the estimate loses powers (B/X^(3/4))^(4−β) below and (B/X^(3/4))^(−β) above, respectively.

If cU>X, then u_0u_1u_2>X. Stop the joint product of smooth prime-power factors after it first reaches X/y; the stopped product is at most X. The [positive divisor moment inside the stopped CRT modulus](ramanujan_erdos699_three_shift_truncated_smooth_moment_20261211.md) now gives proportion ≪(X/y)^(−β) H_y(β)^3 with log H_y(β)=O_δ(t e^t), t=β log y. That part saves essentially β log X, enough for the claimed rate. The c=2 smooth count contributes at most (2X)^(1−β)F_1(s).

Finally log F_k(s)≪_(k,δ) log log(3y)+t e^t. Indeed split p^(−s)=p^−1 + p^−1(p^β−1), use p^β−1≤β e^t log p, and sum log p/p≪log y. Set β=min(1−δ,(log u−2log log u)/log y). Then t e^t=O(u/log u) and β log X approaches min(log X,u log u) to within the desired fixed relative error after choosing δ small. The Rankin factors and shell count give the claimed O_ε(log log X) overhead. For fixed A in the polylogarithmic cutoff, that overhead is o(log X).

This bound does not claim that the 3/4 coefficient is optimal. It uses two related ingredients from the preceding notes: stopping the CRT product only when necessary, and otherwise paying for the reduced denominator with its actual modular root count.

## Second-order logarithms and edge columns

The [second-order stopped-moment calculation](https://github.com/eliottcassidy2000/math/commit/b8b3543d17d20d8fb9a87f0926194e29b9354542) also upgrades the weighted shell bound. By Chebyshev's prime bound on multiplicative intervals and comparison with the integral of (exp(v)−1)/v on [0,t],

    Σ_(p≤y) (p^β−1)/p ≪ 1 + exp(t)/(1+t).

For example, group primes with k≤log p<k+1. Their reciprocal sum is O(1/(k+1)), and the resulting positive sum of (exp(β(k+1))−1)/(k+1) is bounded by a constant times that integral up to an O(1) endpoint term. Thus log F_k(s)≪_(k,δ) log log(3y)+exp(t)/(1+t); the normalized H_y moment obeys the same bound. If log y≥(1+η)log u for a fixed η>0, take t=log u+log log u and β=t/log y; β stays bounded away from one. The exceptional proportion is then at most

    exp[−(3/4)u(log u+log log u)+O_η(u+log log X)].

The last O(log log X) includes the shell count and unnormalized smooth parameter series; no smaller error is asserted when it dominates u.

If the missed column is at an edge, specifically j≤n^(1−κ) or n−2j≤n^(1−κ) for fixed 0<κ<1, one of b and c−2b is O(c X^(−κ)). The bound for d is then O(c³U/X^(2+κ)), so the shell-balance point becomes B=X^((3+κ)/4). All other estimates are unchanged, including the separate c=2 case. Both the first- and second-order savings therefore hold in these restricted row sets with 3/4 replaced by **(3+κ)/4**.

## Finite checks

The replay checks 6,201 modular fibers, allowing c to have arbitrary prime factors, and 49,665 dyadic shell exponent inequalities. These are checks of the uniform ingredients, not numerical evidence for the asymptotic itself. Execute as a JavaScript function body.

```js
function gcd(a,b){return b?gcd(b,a%b):a}
function omega(n){let k=0;for(let p=2;p*p<=n;p++)if(n%p===0){k++;while(n%p===0)n/=p;}return k+(n>1?1:0)}
let fibers=0, envelopes=0;
for(let c=2;c<=700;c++)for(const U of [1,2,3,4,6,10,15,22,42,63,210]){
 if(gcd(c,2*U)>4)continue;
 const R=new Map();for(let b=1;b<=c/2;b++)if(gcd(b,c)===1){
   const a=(2*U*b*b*b)%c;
   R.set(a,1+(R.get(a)||0));
 }
 if(Math.max(...R.values())>4*3**omega(c))throw Error("root bound");
 fibers++;
}
for(let h=4;h<=80;h++)for(let j=0;j<=h;j++)for(let k=1;k<16;k++){
 const beta=k/16,s=1-beta;
 const lhs=s*j+Math.min(3*j-2*h,h-j),rhs=(1-.75*beta)*h;
 if(lhs>rhs+1e-12)throw Error("shell envelope");
 envelopes++;
}
return {fibers,envelopes};
```
