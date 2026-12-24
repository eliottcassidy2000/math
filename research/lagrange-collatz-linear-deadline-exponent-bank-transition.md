# Odd-power drop banks on a linear deadline: entropy and the Gaussian window

Retain the [fixed-slack setup](https://github.com/eliottcassidy2000/math/commit/9204be49e3b163147c469224e323193ade9c56f3) with q=v₂(a+1)≥2 and the first q mandatory odd shortcut branches. Set g=log₂3, h=g−1, μ=1−g/2, σ=g/2, and λ*=h/μ≈2.81884. Here m is the number of permitted steps **after** the q mandatory steps; m is allowed to grow linearly with q. We always take bases beyond the finite affine cutoff for that q,m.

Let p_good(q,m) be the exact fraction of odd exponent classes mod 2^m hitting below their own start by q+m. This fraction is the same for every depth-q base. Let B(q,m) be the minimum fixed bank covering all sufficiently large bases of depth q. The regimes are:

1. If h<λ<λ* and m=floor(λq), put pλ=(1−h/λ)/g and Iλ=λ[1−H₂(pλ)]. Then p_good=Θ_λ(q^(−1/2) 2^(−q Iλ)). In particular log₂ B=q Iλ+O_λ(log q).
2. If m=floor(λ*q+u√q) with fixed real u, then p_good tends to Φ(μu/(σ√λ*)). The bank has the general deterministic upper O_u(q); no bounded-bank assertion is made in this window.
3. If λ>λ* and m=floor(λq), a bank of **constant size** suffices for all sufficiently large q. Any fixed integer b>1/[1−H₂(pλ)] works. A single exponent never covers every base at a finite horizon for q≥2: take a residue whose tail starts with one half and then stays odd through the horizon. Its coefficient is already above 1 after the half and thereafter increases.

If m≤hq there is no hit. Here H₂ is binary entropy and Φ is the standard normal distribution function. The theorem concerns finite first drops of the tested powers, not convergence of their bases.

## Exact walk; no stochastic hypothesis on the natural-number orbit

In the depth-exact rail, uniform odd exponents mod 2^m biject with the possible even residues of the spill y modulo 2^m by the elementary power-cylinder rule. Each parity word of length m with a first even branch is obtained exactly once: the t-bit parity-to-residue bijection follows by solving recursively for the first parity and then dividing the chosen affine step by two. Thus the **finite residue census** is exactly a fair binary walk with first bit forced to zero, not a heuristic independence assumption about actual orbits.

With U_t counting odd bits through tail time t, put S_t=t−gU_t. The first increment is 1; later increments are independently 1 and 1−g with equal probabilities under uniform finite residues. The first-hit event is max_(t≤m) S_t>hq. Indeed the coefficient of the starting x is 2^(hq−S_t); eventual actual drop matches the strict coefficient gate uniformly for all the finitely many addresses. Equality is impossible for positive q by unique factorization of powers of 2 and 3.

## Subcritical, critical, and supercritical comparisons

For λ in the open subcritical interval, the terminal binomial tail is Θ_λ(q^(−1/2)2^(−q Iλ)) by Stirling and the geometric bound on the ratio of adjacent binomial masses (the forced first bit and rounding cost bounded factors). The first-hit probability is at least this terminal probability. For the reverse bound sum terminal tails over t≤m. On t/q between h and λ the exponential base-2 cost is qF(t/q), with
    F(v)=v(1−H₂((1−h/v)/g)).
It is strictly decreasing: its derivative at p=(1−h/v)/g is log₂(2(1−p))+(1/g)log₂(p/(1−p)), increasing to 0 at p=1/2 and negative before. On the last fixed fractional interval of times, Stirling is uniform and this derivative is bounded away from zero. The sum there is a geometric multiple of the last terminal tail. On the earlier interval a crude entropy bound has an extra exponential penalty, even after summing O(q) times. This proves the stated matching density order.

For the Gaussian window, max_(t≤m) S_t−S_m is tight uniformly in m. Reverse the increments: the negative of a sum of r of the fair increments has an exponentially decreasing probability of exceeding x, bounded by e^(−ηx)ρ^r with some η>0 and ρ<1 because the original mean μ is positive. If the reversed segment includes the forced first increment, its negative contribution is −1 and cannot increase the maximum. Summing over r bounds the overshoot by a constant times e^(−ηx). The central limit theorem for the final fair binomial sum therefore also applies to the maximum at √q scale. The final mean is μm+(1−μ) and the variance σ²(m−1), giving the displayed Φ limit.

For λ>λ*, missing the crossing requires missing it at the terminal time. The latter probability is a binomial upper tail with exponent m[1−H₂(pλ)]+O_λ(log q). This gives an exponential upper bound on the missing fraction.

## From measure to covering every depth-q mark

Let G be the odd unit group mod 2^m, and K the reference-base good classes. Every base is represented by a mark s∈G; k tests it by sk∈K. Uniformly over sufficiently large lifts, a fixed bank is precisely a translate cover. Counting gives B≥1/p_good. Choosing k independent uniform translates leaves at most |G|(1−p_good)^k uncovered in expectation; if less than 1, some choice covers every mark. Below and at criticality take k=O((log |G|)/p_good) and then fix the resulting bank; enumeration or greedy averaging can find one. Above criticality use the exponential smallness of 1−p_good and the displayed constant b. No statistical assertion about independently sampled powers of any one fixed positive integer enters the argument.

## Exact rational sanity checks

At q=512 the exact census at u=−2,0,2 gives approximately 0.39754, 0.52485, 0.64250. Counts below are exact BigInts, with only displayed ratios rounded down.

```js
function exact(q,m){
  const P=3n**BigInt(q), D=1n<<BigInt(q);
  let live=[1n],cut=-1,next=P;
  for(let t=1;t<=m;t++){
    if(t>1){const b=Array(live.length+1).fill(0n);for(let r=0;r<live.length;r++){b[r]+=live[r];b[r+1]+=live[r];}live=b;}
    while(next<(D<<BigInt(t))){cut++;next*=3n;}
    for(let r=0;r<=cut&&r<live.length;r++)live[r]=0n;
  }
  const total=1n<<BigInt(m-1),bad=live.reduce((a,b)=>a+b,0n);
  return {good:total-bad,bad,total};
}
function fraction(n,d){return Number(n*1000000000n/d)/1e9;}
const g=Math.log2(3),lambda=(g-1)/(1-g/2);
for(const q of [32,64,128,256,512]){
  console.log(q,[-2,0,2].map(u=>{
    const m=Math.floor(lambda*q+u*Math.sqrt(q)),r=exact(q,m);
    return fraction(r.good,r.total);
  }));
}
```

- [Fixed-slack address product](https://github.com/eliottcassidy2000/math/commit/9204be49e3b163147c469224e323193ade9c56f3) gives a sharper polynomial saving at a shorter deadline than this linear-rate argument.
- [Exact reverse-depth sieve](https://github.com/eliottcassidy2000/math/commit/2eb0d4b64cf3be7f1a1dfc83fe9a6f9de25cb80d) includes common-future witnesses and thus studies a different observable.
- [Joint power cylinders](https://github.com/eliottcassidy2000/math/commit/955a360b0420c57df79694666a2a16c2c6360c62) turn the family of powers into one shared mark rather than independent trials.
- [Critical delay moment](https://github.com/eliottcassidy2000/each-problem/commit/cba2247b6ce4498696571c5c5505ef02179b21d1) is a different scaling limit; there the tail exponent prices a moment, while here positive drift creates the Gaussian transition in the number of eligible exponent marks.
