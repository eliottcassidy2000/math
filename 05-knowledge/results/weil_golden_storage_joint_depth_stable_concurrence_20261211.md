# A stationary depth process for stable golden storage, and when the worst bin changes

The [single-depth stable transition](https://github.com/eliottcassidy2000/math/commit/169ee23903e5383f874a8f2ebeaf742a0b8450dd) determines the fluctuation at a given depth, but not whether the same bins cause it after more slots are added. In the colored gamma-clock model, the normalized losses across finitely many depth offsets converge jointly to a stationary stable process. At large offset j, the probability that the same bin supplies the largest individual loss has a sharp form: a constant times j^(-1/2) exp(−j I(αv)). The prefactor depends on full discarded-tail marks, not only first omitted jumps. The limit takes M→∞ at fixed offsets first; no uniform claim for a growing depth gap on the original finite model is made.

## The joint process

Use the notation of the single-depth theorem. There are M independent bins of gamma jumps with parameter α>0 each, L/log M→c, I(u)=u−1−log u, b<1/α with I(αb)=1/c, and κ=1/b−α. Work in either stable regime 0<κ<1 or 1<κ<2. Let a_l be the exact 1/M lower gamma quantile at depth l, that is for Gamma(l+1, rate α). With W_l the normalized loss at depth l and μ_l the mean unnormalized loss in one bin, use
```
Z_(M,j)=exp(a_(L+j)+γ) (α M W_(L+j) − 1_(κ>1) M μ_(L+j)),
v=log(1+κ/α)/κ.
```
Here γ is Euler's constant. For every fixed integer j≥0, the density ratio for gamma shapes L+j+1 and L+1 at a_L+t converges to (αb)^j, and gamma lower-tail slopes both tend to κ. In detail that density ratio is (α(a_L+t))^j/[(L+1)···(L+j)]. Together with the local ratio exp(κt), exact quantile normalization gives a_(L+j)−a_L→jv.

From the first omitted clock, let S_0=0 and S_j be the subsequent arrival times of a fresh rate-α Poisson process. Set
```
V_j=Σ_(k≥j) exp(−(S_k−S_j)),    A_j=exp(jv−S_j)V_j.
```
The future trajectory is independent of the first omitted clock. The limiting radial atoms x form a Poisson process on x>0 with intensity κ x^(-1−κ) dx; attach an independent copy of (A_j) to each x. The limiting coordinates have common jumps x A_j, summed without compensation for κ<1 and with full centered compensation for 1<κ<2. In particular their joint characteristic exponent on any finite set of offsets is
```
∫₀^∞ κ x^(-1−κ) E[ exp(i x Σ t_j A_j) − 1
                        − 1_(κ>1) i x Σ t_j A_j ] dx.
```
For bounded first-clock windows this follows from the ordinary marked Poisson convergence and E₁^−1(u)~exp(−γ−u). To remove the window use the scalar tail estimates from the single-depth proof at offset zero: at every fixed offset the unnormalized contribution is bounded by the one at zero, and the scale change exp(a_(L+j)−a_L) stays bounded. For κ<1 the left tail is absent with high probability and the right tail has small mean. For κ>1 its centered right tail has small variance and its left tail has small mean. The full gamma denominator is negligible by the same estimate as at a single depth (a finite number of fixed offsets does not change its exponential rate). This establishes finite-dimensional convergence, not just a matching marginal law.

Shift depth by k. In clock coordinates y=−log x the displacement is y→y+S_k−kv, after which the future increments are fresh. The change of intensity has mean multiplier exp(κkv) E exp(−κS_k)=1, since E exp(−κS_k)=(α/(α+κ))^k. Therefore the process is stationary, including its centered version. A two-sided extension follows by consistency. The spectral common-jump calculation below is in the same general spirit as [spectral tail measures](https://arxiv.org/abs/1710.08358), but uses the explicit future trajectory of this clock model.

## Shared jumps and the same-bin probability

Put η=1/v−α (strictly between 0 and κ), write V_λ=1+Σ exp(−s) for a fresh rate-λ clock, and let μ_κ=E[V_α^κ]. The intensity of a jump exceeding 1 at both depths 0 and j is exactly
```
D_j = E[min(V_0, exp(jv−S_j) V_j)^κ].
```
Moreover let P_j be the probability the largest individual jump at both depths is the same atom. The maximum is unique almost surely. This limit also describes the same-bin probability in the original boards at a fixed offset, since on bounded windows the maximizing points converge and outside-window maxima are negligible. On the right this last assertion follows by any moment bound of order >κ on a whole tail mark, even when the sum itself needs compensation; on the left it follows from the probability of any clock there.

For j→∞, set
```
K_j = [E(V_(1/v)^(κ−η)) E(V_α^η)] /(v sqrt(2π j)) · exp(−j I(αv)).
```
Then
```
D_j ~ [κ/(η(κ−η))] K_j,
P_j ~ [π/(μ_κ κ sin(πη/κ))] K_j.
```
In particular the *same-bin probability*, not just a covariance proxy for a stable law, has the exponential rate I(αv) and the square-root prefactor.

To prove the first formula, condition on S_j=jv+t. For fixed t, the preceding j−1 arrival times are the ordered values of j−1 independent uniforms on (0,jv+t). On bounded clock intervals this uniform sample converges to a Poisson process of rate 1/v. It is independent of V_j, and
```
V_0 = 1+Σ_(1≤k<j) exp(−S_k)+exp(−S_j)V_j
       ⇒ V_(1/v), independently of V_j.
```
Uniform moment control is easy when S_j≥jv/2: for the uniform points the exponential moment of their sum of exp(−s) is at most exp((2/v)∫₀^∞[exp(u exp(−s))−1]ds), and the mean beyond a fixed position R is O(exp(−R)). When S_j<jv/2 use V_0≤j+V_j. Stirling gives
```
f_j(jv) ~ exp(−j I(αv))/(v sqrt(2π j)),
f_j(jv+t)/f_j(jv) → exp(ηt)
```
for the Gamma(j,α) density. Log-concavity bounds the ratio by exp((η−1/(jv))t) everywhere in its domain. For positive t use exp(−κt) E[V_j^κ] to bound the shared jump integrand; for negative t near the saddle use the uniform moment bound above, and the s<jv/2 part is negligible even with the crude polynomial factor. Dominated convergence now reduces the prefactor to
```
∫_R exp(ηt) min(A,exp(−t)B)^κ dt
    = κ A^(κ−η) B^η/[η(κ−η)].
```
Here A and B are the two independent limiting marks. This change of the early rate from α to 1/v is why leaving both marks until after conditioning matters.

For the largest-jump concurrence, let A=A_0, B=A_j and use an independent companion pair (A',B'). By the Poisson void formula, an atom at x with marks A,B wins both coordinates with probability exp(−x^(−κ) H_j), where
```
H_j=E[max((A'/A)^κ,(B'/B)^κ) | A,B].
```
Integrating in x gives P_j=E[1/H_j]. Each marginal mark has κ-moment μ_κ by stationarity, so H_j is between μ_κ(A^(−κ)+B^(−κ)) and that expression times (1−D_j/μ_κ). Indeed the missing minimum is at most D_j max(A^(−κ),B^(−κ)). Hence the same conditioning integral evaluates P_j, now with
```
∫_R exp(ηt)/(A^(−κ)+exp(κt)B^(−κ)) dt
   = π A^(κ−η) B^η/[κ sin(πη/κ)].
```
This is Euler's beta integral after u=exp(κt)(A/B)^κ. The same domination applies because the reciprocal is at most the earlier minimum. These two formulas also imply the lagged stable coordinates become independent: the cross-characteristic exponent is bounded by a constant times E[min(A,B)^κ] for κ<1, and by a constant times E[min(A,B) max(A,B)^(κ−1)] for κ>1. Split the radial integral at the inverses of the larger and smaller marks using |exp(iu)−1|≤min(2,|u|); the latter expectation tends to zero by Hölder since both κ-moments stay fixed. This is an iterated limit, not a claim of no finite-gap dependence, and neither critical endpoint is needed.

## Numerical control: omit the marks on purpose

For the proxy with both marks replaced by one, the exact shared intensity is P(Gamma(j,α)≤jv)+P(Gamma(j,α+κ)>jv), by an exponential tilt whose prefactor is exactly one. Its ratio to the predicted proxy asymptotic tends to one (at α=1, j=1000 it is about 0.9773 for κ=0.5 and 0.9953 for κ=1.5). The computation below evaluates positive tail series and checks the saddle scale; it does not pretend to check the full mark prefactor numerically.

```js
function pTail(j,z,up){
 const k=up?j:j-1;
 let logfact=0;for(let i=2;i<=k;i++)logfact+=Math.log(i);
 let term=1,series=1;
 if(up){
   for(let i=k+1;i<=k+100000;i++){term*=z/i;series+=term;if(term<1e-16*series)break;}
 }else{
   for(let i=k;i>=1;i--){term*=i/z;series+=term;if(term<1e-16*series)break;}
 }
 return Math.exp(-z+k*Math.log(z)-logfact)*series;
}
function trial(alpha,kappa,j){
 const v=Math.log1p(kappa/alpha)/kappa;
 const eta=1/v-alpha,I=alpha*v-1-Math.log(alpha*v);
 let exact=pTail(j,alpha*j*v,true)+pTail(j,(alpha+kappa)*j*v,false);
 let C=kappa/(eta*(kappa-eta)*v*Math.sqrt(2*Math.PI));
 return [alpha,kappa,j,exact/(C/Math.sqrt(j)*Math.exp(-j*I))];
}
for(const k of [0.5,1.5])for(const j of [50,200,1000])console.log(trial(1,k,j));
```

## Three archive draws

- [Totient post-burst trajectories](https://github.com/eliottcassidy2000/math/commit/014c73b93d0320f9484b904860a4d89a678bd4c1) attach whole fresh paths to rare clocks instead of retaining only a one-dimensional mark.
- [Farey order-statistic coefficients](https://github.com/eliottcassidy2000/math/commit/a3540cc1666092182e26ea3c68434fdcc7836332) keep the conditional overlap count before averaging; that prompted conditioning on the actual terminal clock in the gamma bridge.
- [The MRB tilted boundary coefficient](https://github.com/eliottcassidy2000/math/commit/ea0ca9e6dd703f2705ef47b3579d15e3ee92adff) preserves a local saddle term through a second observable; the saddle in this problem changes the arrival rate in one tail mark and not the other.
