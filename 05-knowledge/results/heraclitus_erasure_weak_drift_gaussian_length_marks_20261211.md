# Extreme binary repair islands retain two Gaussian length marks as the bias vanishes

2026-12-11. **PROVED for iid binary residuals.** This combines [Cauchy's fixed-bias length transform](cauchy_binary_erasure_island_length_marked_poisson_20261211.md) with [Riemann's depth-only crossover](https://github.com/eliottcassidy2000/math/commit/8ae06a7a354e2fa51dc8bc232355615e21587f44). The extra issue is that the chance of the successful downward path under the swapped bias tends to zero, so a fixed-bias conditional bound cannot just be reused.

In row n let p=(1+μ)/2, q=(1−μ)/2, ρ=q/p, κ=−log ρ, and v=4pq/μ³. Suppose μ→0 and N=nμ²→∞. Use the depth cutoff h=floor(log(nμ(1−ρ))/κ). At each upward record excursion of depth L≥h, mark the location of its start divided by n, and attach
```
κ(L−h),  (ℓ−h/μ)/sqrt(hv),  (τ−ℓ−h/μ)/sqrt(hv).
```
Here τ is the entire excursion duration, and ℓ is any depth-maximizing island's length within that same excursion. Then the marked arrivals converge to a rate-one Poisson process on (0,1), with independent mean-one exponential, standard Gaussian, and standard Gaussian marks. The process is independent of the limiting standardized majority fluctuation. More generally replacing log(nμ(1−ρ)) by log(nμ(1−ρ))+x gives rate exp(−x) with the same conditional marks. In particular the winning island has the two Gaussian marks with this deterministic h-centering, when ties between excursions are broken using depth and time rather than length. For that assertion one may first take a cutoff with fixed negative x, then let x decrease to −∞.

## Passage times in a triangular array

For the unrestricted favored passage by one level write A(z)=2pz/(1+sqrt(1−4pqz²)). Its duration T has mean 1/μ and variance v. The Catalan law at T=2j+1 bounds its mass by a constant times (j+1)^(-3/2) exp(−μ²j); hence E T^k=O(μ^(−2k+1)) for k=1,2,3. The h-level favored passage is a sum of h independent copies, so the Lyapunov ratio is O((hμ)^−1/2). Here hμ∼log(N)/2→∞.

Write σ_h for the first visit to depth h. Cauchy's exact conditional two-variable transform for (σ_h, τ−σ_h) is the product A(z)^h A(w)^(h+1) times the factor
```
F(z)/F(1),   F(z)=(1−ρ A(z)^2)/(1−(ρ A(z)^2)^(h+1)).
```
For z=exp(i s/sqrt(hv)), |A(z)−1|≤|s|/(μ sqrt(hv))=O(sqrt(μ/h)). Dividing this bound by 1−ρ gives O((hμ)^−1/2). In the denominator the term being subtracted has absolute value ≤ρ^(h+1)→0. Thus the extra factor tends to 1 and the two normalized passages converge jointly to independent normals. The difference between h and h+1 steps is negligible under this scaling. By differentiating the conditional transform at 1 one also gets E[τ | L≥h]=O(h/μ): discard the nonpositive derivative of the numerator factor, and bound the denominator contribution by 2(h+1)ρ^(h+1)/(μ(1−ρ^(h+1))).

For y≥0 fixed, use the same result at h+ceil(y/κ). The centering difference on the displayed scale is O((hμ)^−1/2) and the scale ratio tends to one. Gambler's ruin gives P(L≥h)= (1−ρ)ρ^h/(1−ρ^(h+1)), so the conditional depth tail tends to exp(−y). This proves independence of the exponential excess from the Gaussian pair.

## Tied endpoints without dividing by a small survival probability

Before σ_h, switch to the downward-drift law conditioned to hit −h before +1. Each failed attempt that returns to zero without hitting either barrier is a down step followed by an upward return. Its defective generating function β_h has β_h(1)≤q, because the unrestricted return against the drift from −1 has probability ρ. Moreover β'_h(1)≤q(1+1/μ), by the unrestricted return transform ρ A. The elapsed time to the last zero before σ_h, conditional on success, has normalized transform (1−β_h(1))/(1−β_h(z)): every failed loop restarts the same experiment, so conditioning on eventual success cancels its small probability. The expected elapsed time is thus O(1/μ). This bounds all prehit ties for the start.

After σ_h the original upward drift starts afresh. Its last time weakly below its new starting level is O_P(μ^−2), even without stopping at the next record: at time m=ceil(u/μ²), the position is at least μm/2 except with probability O(exp(−cu)); from that position the chance of ever returning to zero is at most ρ^(μm/2). An optimizing start cannot occur after σ_h except if this fresh walk hits level +h and then returns to zero, which has probability ≤ρ^h=o(1). Consequently all same-excursion optimizing lengths satisfy ℓ−σ_h=O_P(μ^−2). This is negligible since sqrt(hv) is of order μ^−2 sqrt(hμ). The subsequent recovery is marked separately, rather than counted as part of the actual island.

## Poisson clock and majority independence

Successive record excursions are independent. At deterministic rank K=floor(nμ), each excursion exceeds h with probability asymptotic to 1/K. Thus the product rare-event limit gives a marked rate-one process at deterministic times i/K. Kolmogorov's inequality with K v=O(n/μ²) makes physical starts uniformly differ from those times by o_P(1) after division by n. In the same way the actual number of starts lies within an o_P(K) window about K; one can choose deterministic shrinking relative windows with width much larger than sqrt(n). A union bound at the window edges removes both the random rank endpoint and a possible unfinished last excursion.

At deterministic rank K_y=floor(nμ+y sqrt(n)), the centered renewal time has standard deviation of order sqrt(n)/μ, and the same Lyapunov calculation with h replaced by K_y gives its normal limit (ratio O(N^−1/2)). In its joint characteristic function with a bounded marked Laplace test, the per-excursion mixed term is bounded by a constant times
```
(μ/sqrt(n)) E[(τ+1/μ) 1_(L≥h)].
```
Sum over O(nμ) excursions and use E[τ | L≥h]=O(h/μ): the bound is O(h/sqrt(n))=O(log(N)/sqrt(N))→0. The joint transform therefore factors. Testing against each renewal rank K_y and using the preceding endpoint sandwich gives independence from the standardized record count. Reversal of the n increments and the one-sided hitting probability give max_(j≤n) S_j−S_n=O_P(1/μ)=o_P(sqrt(n)); the terminal walk, hence the majority fluctuation, has the same independent limit. The alternative lane that uses the minority outside its repair island beats the majority by at most the sum of the initial and final one-sided overshoots, also O_P(1/μ), while hμ→∞. Thus it does not affect the winning-island interpretation.

No independence of biased Rule 30 probes or deterministic single-seed behavior is assumed.

## Replay of the exact transform in the weak-bias scaling

The six numerical fixtures below evaluate the centered joint log-Laplace transform at a fixed pair of arguments and compare with the independent-normal value; the proof gives the limit and the tie control.

```js
for (const mu of [.025,.01,.004]) for(const m of [256,4096]){
  const p=(1+mu)/2,q=1-p,r=q/p,h=Math.ceil(m/(-Math.log(r)));
  const w=Math.sqrt(h*4*p*q/mu**3);
  const la=t=>{const z=Math.exp(t/w);return Math.log(2*p*z/(1+Math.sqrt(1-4*p*q*z*z)))};
  const f=t=>{const x=la(t);return Math.log1p(-r*Math.exp(2*x))
    -Math.log1p(-(r**(h+1))*Math.exp(2*(h+1)*x))};
  const a=-.5,b=-1;
  const got=h*la(a)+(h+1)*la(b)-(a+b)*h/(mu*w)+f(a)-f(0);
  if(Math.abs(got-(a*a+b*b)/2)>.01) throw Error([mu,m,got]);
}
```
