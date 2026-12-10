# MRB: the first negative coefficient and a Poisson median law

Let u_n=log(n)/n, a=u_2=u_4, b=u_3>a, and put

    M(z)=Σ_(n≥2) (-1)^n (exp(z u_n)−1),
    H(z)=M(z)/z

with the removable value at zero. Then M(1) is the [MRB constant](https://oeis.org/A037077/a037077_6.pdf). This extends the repo's [signed gain and 7/8 endpoint calculation](mrb_zero_derivative_7_8_f1_clocks_20261205/README.md), but differentiates **before** recentering. The extremum controlling the new clock is an interior one, at the old collision u_2=u_4, rather than the 7/8 edge.

**Results.** For each integer m≥0, H^(m) has exactly one real zero r_m, simple, and r_(m+1)<r_m. The first negative Maclaurin coefficient of M is at degree 10: degrees 1 through 9 are positive, and all subsequent degrees are negative. Equivalently r_8>0>r_9. Let μ_m be the unique positive number with P(Poisson(μ_m)≤m)=1/2. Then, for an absolute c>0,

    r_m = −μ_m/a + O(exp(−cm))   as m→∞.

This does not give arithmetic information on whether M(1) is rational.

## The uncentered single switch and its hierarchy

The rates decrease strictly after n=4 toward zero; adjacent odd-even pairs make M normally convergent on compact subsets since the pair differences of their rates are summable. Integrate each pair using (exp(zu)−1)/z=∫_0^u exp(zs) ds. Up to endpoints,

    H(z)=∫_E exp(zu) du − ∫_a^b exp(zu) du,
    E=⋃_(j≥2) [u_(2j+1),u_(2j)].

In particular E contains the entire interval [u_5,a], and E⊆[0,a]. For m≥0 the normalized real transform exp(−az) H^(m)(z) decreases strictly, since its derivative integrates u^m(u−a) on the positive band and the negative of u^m(u−a) on the negative band. It ranges from +∞ to −∞ (use a positive-length subinterval separated from a on each side). This gives a unique simple zero. At r_m,

    H^(m+1)(r_m)
      = H^(m+1)(r_m)−a H^(m)(r_m)
      < 0,

so r_(m+1)<r_m. The same positive/negative supports give a zero-free region for nonreal z with |Im z|≤π/a, because the imaginary part of exp(−az) H^(m)(z) has strict sign there. This strip argument alone does not govern zeros beyond it.

For k≥1, M^(k)(0)=k H^(k−1)(0)=Σ(-1)^n u_n^k. The decaying alternating tail from n=5 implies a lower bound for k=9 of Σ_(n=2)^10 (-1)^n u_n^9−u_11^9, and an upper bound for k=10 of Σ_(n=2)^8 (-1)^n u_n^10. Exact interval arithmetic below bounds these respectively above 7512/10^10 and below −10214/10^10. Root ordering gives the sign for every other k.

## Why the clock is a Poisson median

For sufficiently large m, put k=m+1 and λ=−z>0. Multiply H^(m)(−λ) by λ^k/Γ(k). If E were the full [0,a] and the negative interval were [a,∞), the result would be

    2 F_k(λa)−1,

where F_k is the standard rate-one Gamma(k) CDF. The actual positive band agrees with the full one for u∈[u_5,a], and the negative band agrees through b. Their discrepancy from the Gamma balance is bounded in absolute value by

    P(G_k≤λu_5)+P(G_k≥λb)   for G_k ∼ Gamma(k,1).

Write x=λa. Uniformly on |x−k|≤3√k, these two omitted tails are O(exp(−c_0 k)): u_5<a<b are fixed and Chernoff applied to (1−t)^(-k) gives the rate function y−1−log y>0 at y≠1. At the two ends of this window the reference 2F_k(x)−1 has opposite signs of absolute size at least 7/9 by Chebyshev. Thus both x=−a r_m and the Gamma median lie in the window for large k. The Gamma density there is ≫k^(-1/2), by Stirling and expansion of log(x/k) for x=k+O(√k). The mean-value theorem makes their distance O(√k exp(−c_0 k)), which is O(exp(−ck)) for smaller c. Finally integration by parts gives

    1−F_k(x)=exp(−x) Σ_(j=0)^(k−1) x^j/j! = P(Poisson(x)≤k−1).

The clock is therefore the inverse Poisson balance at probability 1/2, not the mode. Exponential error arises because the first missing positive interval is a fixed distance below the balancing cut. This is a concrete local-to-global reduction for the derivative roots: only after exponential tilting, the remote bands cannot affect the asymptotic at algebraic accuracy. It differs from the recentered derivative law, where the weighting has a hole at the candidate maximum.

## Replay (Node.js, all sign certificates exact)

For integer n≤11, use log n=2 Σ_(i≥0) ((n−1)/(n+1))^(2i+1)/(2i+1). Each retained term costs less than one unit of fixed-point rounding, and the omitted sum is bounded by the first omitted numerator divided by its denominator and by 1−((n−1)/(n+1))². The following computes lower/upper endpoints for u_n on the scale D and raises them to integer powers before comparing.

~~~js
const D=10n**42n, M=100n;
function U(n) {
  const a=BigInt(n-1), b=BigInt(n+1);
  let lo=0n;
  for(let i=0n;i<M;i++){
    const j=2n*i+1n;
    lo+=2n*D*a**j/(j*b**j);
  }
  const j=2n*M+1n, v=2n*D*a**j*b*b, w=j*b**j*(b*b-a*a);
  return [lo/BigInt(n),(lo+M+v/w+1n)/BigInt(n)+1n];
}
function prefix(k,N){
  let lo=0n,hi=0n;
  for(let n=2;n<=N;n++){
    const [a,b]=U(n).map(x=>x**BigInt(k));
    if(n%2){lo-=b;hi-=a;}else{lo+=a;hi+=b;}
  }
  return [lo,hi];
}
const L=prefix(9,10)[0]-U(11)[1]**9n, Q=prefix(10,8)[1];
if(!(L*10n**10n>7512n*D**9n && Q*10n**10n< -10214n*D**10n))
  throw Error("interval check failed");
console.log("Degrees 9 and 10 certified.");
~~~

## Next checkpoints

One can quantify the first exponentially small correction by subtracting the missing positive band just below u_5 and the omitted negative tail above b, then comparing their large-deviation rates. An independent question is whether the positive density in the root-removed transform gives rational approximants whose denominator growth is compatible with proving anything arithmetic about M(1); the sign result and Poisson law alone do not do so.
