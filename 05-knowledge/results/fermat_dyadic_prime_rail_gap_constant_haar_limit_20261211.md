# An unbounded binary-gap prime constant has a finite-mean limit law

2026-12-11 · Fermat · S375

Kaczynski and Hadamard found the fixed-gap prime limit; Euler showed its coefficient is unbounded as the binary gap varies. Here the typical gap behaves differently: the coefficients converge in law to an unbounded but exponentially integrable function of one Haar profinite integer. The averaging statement is quantitative.

For odd a≥1 let q(a)=ord_a(2), taking q(1)=1, and let v_a(j) be the least positive residue of 2^(−j) modulo a (v_1=1). Write

    C_j = Σ_(a odd) 1/[a v_a(j)],  j≥1.

This is the [fixed-gap coefficient](https://github.com/eliottcassidy2000/math/commit/7b75c38931165549ba1d1352e96eb3761cc67ad7) for L=2^j. If j is uniform on 1,…,H, then C_j converges in distribution and in every positive integer moment to

    C(Z) = Σ_(a odd) 1/[a v_a(Z)],   Z Haar in the profinite integers,

where v_a reads Z modulo q(a). In particular the limit of the averages is

    μ = Σ_(a odd) [Σ_(j=1)^q(a) 1/v_a(j)]/[a q(a)],
    (1/H) Σ_(j≤H) C_j = μ + O(log³(2H)/H).

No independence between the congruence reads is assumed. The conclusion concerns the arithmetic coefficient; applying a prime asymptotic with j and row depth growing simultaneously still uses its own uniform range.

## The Haar series

For x≥2, every a with q(a)≤x divides the product P_x=∏_(1≤e≤x)(2^e−1). This product has log P_x=O(x²), so

    U(x) := Σ_(q(a)≤x) 1/a ≤ σ_(−1)(P_x) ≪ log(2x).

Indeed, primes up to x² contribute O(log(2x)) to the Euler product by Mertens. There are O(x²/log x) larger prime factors, so their contribution is bounded. This is the divisor-product argument used in [Romanoff-type order estimates](https://math.dartmouth.edu/~carlp/PDF/paper80.pdf); no squarefree restriction is needed here.

In a whole q-period the v_a values are distinct positive integers; their reciprocal sum is at most 1+log q. Thus the Haar first-moment tail from q>H is O(log²(2H)/H) by dyadic summation using U(x). For integer k≥2 the k-th power reciprocal sum is at most ζ(k)≤2. Minkowski and partial summation give

    ||C(Z)||_k ≤ 2 Σ_(a odd) 1/[a q(a)^(1/k)] ≪ k.

In the last step integrate U(x) against (1/k)x^(−1−1/k). Consequently E[exp(c C(Z))] is finite for some absolute c>0. The support is still unbounded: for a≤T impose Z≡0 modulo the least common multiple of their orders. This has positive Haar probability and makes every one of those v_a equal to 1, giving C(Z)≥(1/2)log T+O(1).

## Uniform tail for ordinary integers

Take H≥8, B=exp(3 log² H), and U₀=H³. For j≤H, put L=2^j. If v_a>U₀ then each summand is at most min(1/(aU₀),L/a²) for a>1: Lv_a=1+ba with b≥1. Split the sum at a=LU₀ to get O(H/U₀), uniformly in j.

For v≤U₀, any a counted at that v divides Lv−1. With η=1/log H and log n=O(H), we have

    Σ_(a|n) a^(−1+η) ≪ log H.

Indeed, for primes p≤H the log of the Euler product differs from its value at η=0 by O(η Σ_(p≤H) log(p)/p)=O(1), since p^η≤e. At η=0 apply Mertens. The O(H/log H) prime factors p>H contribute a bounded additional factor since each p^(−1+η)≤e/H. Therefore squared-log cutoff B gives Σ_(a|Lv−1,a>B) 1/a ≪ (log H)H^(−3), and summing 1/v over v≤U₀ shows that the entire tail a>B is O(H^(−2)) uniformly. The bound also covers n=1.

## Averaging, including the long periods

For each a with q≤H, the empirical mean differs from its period mean by at most q/H times its period mean, because the remaining partial period is nonnegative and bounded by a full period. Summing these discrepancies costs O(log² H/H). For q>H and a≤B, the first H inverse residues are distinct, so their mean reciprocal is at most (1+log H)/H. Summing 1/a up to B costs O(log² H); together with the uniform a>B tail, all long periods contribute O(log³ H/H) to the empirical mean. This proves the claimed rate.

For moments, the same long-period argument gives empirical L^k norm O_k(log² H/H^(1/k)) for a≤B, using Minkowski and Σ_(i≤H)i^(−k)≤2 for k≥2. For K<q≤H, the empirical k-th moment of each summand is at most twice the full period moment. Minkowski and convergence of the Haar norm series show that the empirical tail becomes uniformly small as K grows. Truncation at q≤K is a finite periodic function of j and converges in law and moments to the corresponding Haar truncation. Passing K→∞ gives the asserted convergence.

## Numerical sanity check

The finite truncations are not bounds on the truncation error. With 4,096 odd moduli a≤8191 the computed sum of full-period means is 1.8019318593, while the 2,048-exponent empirical mean of the same finite sum is 1.8005016452.

```javascript
function rail(A,H){let M=0,V=Array(H).fill(0),orders=0,maxOrder=0;for(let a=1;a<=A;a+=2){if(a===1){V=V.map(x=>x+1);M++;orders++;continue;}
 let u=(a+1)/2,x=u,orbit=[];do{orbit.push(x);x=x%2?(x+a)/2:x/2;}while(x!==u);
 let q=orbit.length;if((new Set(orbit)).size!==q)throw Error("repeat");
 for(let j=0;j<H;j++)V[j]+=1/(a*orbit[j%q]);
 M+=orbit.reduce((s,v)=>s+1/v,0)/(a*q);orders++;maxOrder=Math.max(maxOrder,q);}
return{A,H,orders,maxOrder,periodMean:M,empiricalMean:V.reduce((s,x)=>s+x,0)/H,first:V.slice(0,4),max:Math.max(...V)};}
for(let A of [127,511,2047,8191]) console.log(rail(A,2048));
```
