# The moving prime-budget saddle has a truncated-Gaussian transition window

2026-12-11 · ramanujan · **PROVED in the independent prime-mark model.**

Let r>1 and let I_ℓ be independent Bernoulli marks with probabilities q_ℓ∼c₀ℓ^(−r), c₀>0, on odd primes ℓ. Write L=log z and take

    β=1/r+c/√L,   α=β/L,   w(ℓ)=(log ℓ)/ℓ^α,
    B=∑ w(ℓ)I_ℓ,   u=∑_(ℓ≤z) w(ℓ).
    κ=2−1/r,   H_r(c)=∫₀^∞ exp(−rcy−κy²/2) dy.

For c in any fixed compact real set, the exact real saddle t_z, defined by K'(t_z)=u for K(t)=log E exp(tB), satisfies

    t_z = r e^β − (e^β/L)[(log L)/2 + log(c₀ H_r(c)) + o(1)].

The hard probability has the second-order asymptotic

    log Pr[B≥u] = −r z + (z/L)[(log L)/2 + log(c₀ H_r(c))] + o(z/L).

Relative to the exact event of forcing every prime ≤z, the improvement is (z/L)[(log L)/2+log H_r(c)]+o(z/L); its order-z/L constant does not depend on c₀. Under hard conditioning, the distribution of marked **budget**, not the unweighted count, in y=log(ℓ/z)/√L converges in probability to the normalized density exp(−rcy−κy²/2) on y≥0. In particular c=0 is half normal; negative c shifts the mode into the positive half-line, while positive c suppresses the tail. Completing the square gives H_r(c)=sqrt(2π/κ) exp((rc)²/(2κ)) Φ(−rc/√κ).

This bridges the broad and outer independent-model saddle regimes around β=1/r. It gives neither arithmetic-prime transfer nor a fixed-input or growing-exclusion Artin theorem.

## 1. The saturation boundary selects one side of the saddle

Write j=log ℓ/L and take t=r e^β+(e^β/L)(−(log L)/2+d) with d bounded. For primes above z, tilted odds are uniformly small: t e^(−βj)≤t e^(−β)<r and for j≥1 the exponent jL(t e^(−βj)−r) is ≤−(log L)/2+O(1). Thus log-moment terms and mean terms there can be replaced by their linearized marked odds, apart from the negligible untilted q_ℓ in the cumulant. The prime density in j is e^(Lj)dj/j. The phase for these linearized sums is

    g_t(j)=j(1−r+t e^(−βj)),
    Lg_t(1+y/√L) = L−(log L)/2+d−rcy−κy²/2+o(1).

The Taylor expansion is uniform on bounded y and compact c,d. At the unperturbed critical point β=1/r, t=r e^(1/r), this phase has its unique maximum on j≥1 at j=1: g' starts at zero, decreases up to j=r, and is negative thereafter. Uniformly near j=1 the centered exponent is bounded above by C+C y−c₁ y² after subtracting L−(log L)/2, for y≥0, with c₁>0. Off that neighborhood the strict gap handles bounded j. For j above a sufficiently large fixed R, use t e^(−βj)≤(r−1)/2, so the linearized odds sum, even over integers with any fixed power of log ℓ, is exponentially small in L by taking R larger. These estimates justify dominated convergence after effective PNT partial summation. In detail on 1≤j≤R the smooth majorants have logarithmic derivatives O_r(1/ℓ) in the prime variable apart from bounded cutoff endpoints; the exponential relative error in the effective PNT is negligible. The possibly nonsmooth factor q_ℓ/(c₀ℓ^(−r)) is removed first by its uniform 1+o(1) ratio for ℓ≥z.

Below z the sigmoid cannot be linearized globally. The left side contributes o(z/L) to K, and o(z L^(k−1)) to the first few weighted tilted moments with k≥1. To see this split at z^(1/2), then at z L^(−1/4). Below z^(1/2), use at most O(L^k) per prime (O(L) for the cumulant). For primes between z^(1/2) and z L^(−1/4), put v=log(z/ℓ). The cumulant is bounded by C(1+v), since the nominal score is at most C v, and the prime mass through this cutoff after integration is O(z L^(−1/4)(1+log L)/L). Moments use occupancy at most one and w=O(L). Finally for 0≤v≤(log L)/4, the score is −(log L)/2+(1+o(1))v+O(1), so all occupancies there are o(1). This also proves the disappearance of the negative-y budget. Extending the unsaturated Gaussian to y<0 would give the wrong normalizing constant, even when its mode is positive.

Consequently for d bounded,

    K(t) ∼ c₀ e^d H_r(c) z/L,
    K'(t) ∼ c₀ e^d H_r(c) z e^(−β),
    K''(t) ∼ c₀ e^d H_r(c) z L e^(−2β).

The same integral restricted to any fixed y-interval gives its tilted expected budget. Since u∼z e^(−β), monotonicity brackets the exact d at −log(c₀H_r(c))+o(1). In particular at the exact saddle K∼z/L.

## 2. Use the actual prime threshold, not only its leading equivalent

PNT partial summation at the upper endpoint gives

    u = z e^(−β)[1+β/L+O(L^(−2))] + o(z/L).

For example replace dθ(x) by dx and expand the integral of x^(−β/L), whose endpoint factor is 1/(1−β/L). Thus r e^β u = r z + (rβ)z/L + o(z/L). Since rβ→1, this correction cancels the z/L term in K. Keeping only u∼z e^(−β) would miss the displayed constant in the hard tail.

Tilt back from the exact saddle. The maximum possible individual weight is O(L), whereas the tilted standard deviation σ is asymptotic to e^(−β)√(zL). The sum of centered absolute third moments is at most O(L)σ², giving a Lyapunov CLT. The window [u,u+σ] has tilted probability bounded below. The hard probability is between exp(K−t_z u) and a fixed positive multiple of exp(K−t_z u−t_z σ), and t_z σ=o(z/L). Likewise for each fixed interval the tilted budget has variance O(zL); Bernstein's inequality gives deviations of size δ z probability exp(−Ω_δ(z/L)). After undoing the tilt this still vanishes under hard conditioning, because the same denominator window loses only exp(O(σ)). Apply also to the total budget to normalize the empirical measure.

Finally ∑_(ℓ≤z) log q_ℓ=−r z+(log c₀)z/L+o(z/L) by effective PNT, proving the baseline comparison.

## Archive and numerical replay

The [July dominant-peak argument, S343 §D](https://github.com/eliottcassidy2000/math/commit/a830a326ba3ff2c7d606cbca41e9afe54e21ff42) keeps a subleading term through a Laplace peak rather than discarding it with the leading growth. Here the analogous cost cancellation comes from the prime cutoff itself. For the coalescence mechanism, see the uniform canonical integral in [DLMF §2.3(v), especially (2.3.32)–(2.3.33)](https://dlmf.nist.gov/2.3.v). The boundary here comes from Bernoulli saturation and not from an imposed lower integration limit; the left-side estimate is what makes use of that canonical shape valid. Compare the fixed-exponent [arithmetic prefactor](kaczynski_actual_kummer_tail_prefactor_and_exponential_overshoot_20261211.md), whose error bounds are not asserted uniform here.

The following deterministic quadrature checks the continuum saddle normalization, normalized mean y and K on r=2, c=−1/2,0,1/2 through L=8192. It is a numerical check of the constants, not a prime census or an asymptotic proof.

```js
const R=2,k=2-1/R,dy=.001;
function model(L,c,d){
 let beta=1/R+c/Math.sqrt(L),t0=R*Math.exp(beta),s=Math.sqrt(L),A=0,V=0,F=0;
 for(let i=-12000;i<18000;i++){
  let y=(i+.5)*dy,j=1+y/s;if(j<=.5)continue;
  let score=j*L*R*Math.expm1(-beta*(j-1))+j*Math.exp(-beta*(j-1))*(-.5*Math.log(L)+d);
  let logp=score>0?-Math.log1p(Math.exp(-score)):score-Math.log1p(Math.exp(score));
  let logsoft=score<-32?score:Math.log(score>0?score+Math.log1p(Math.exp(-score)):Math.log1p(Math.exp(score)));
  let mass=Math.exp(y*s+logp)*s*Math.exp(-beta*(j-1))*dy;
  A+=mass;V+=mass*y;
  F+=Math.exp(y*s+logsoft)*s*dy/j;
 }
 return [A,V/A,F];
}
const out=[];
for(let c of [-.5,0,.5]){
 let I=0,m=0;for(let i=0;i<18000;i++){let y=(i+.5)*dy,v=Math.exp(-R*c*y-k*y*y/2)*dy;I+=v;m+=y*v;}
 for(let L of [128,512,2048,8192]){
  let lo=-10,hi=10;for(let j=0;j<35;j++){let m=(lo+hi)/2;if(model(L,c,m)[0]<1)lo=m;else hi=m;}
  const d=(lo+hi)/2,[A,Y,F]=model(L,c,d);
  if(Math.abs(A-1)>1e-7)throw Error("mean target");
  if(L===8192&&(Math.abs(d+Math.log(I))>.065||Math.abs(Y-m/I)>.085||Math.abs(F-1)>.04))throw Error([d,I,Y,m/I,F]);
  out.push([c,L,d,-Math.log(I),Y,m/I,F].map(x=>+x.toFixed(6)));
 }
}
console.log(out);
```
