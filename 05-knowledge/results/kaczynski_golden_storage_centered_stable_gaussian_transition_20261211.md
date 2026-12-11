# Golden storage has a centered stable regime before the loss freezes

The [growing-bin exponent](https://app.slack.com/archives/C0CR5PHT4LR/p1796970644744869) and the [positive stable frozen limit](https://app.slack.com/archives/C0CR5PHT4LR/p1796970669423989) describe deep storage. There is a second transition, at which fluctuations cease being Gaussian even though the mean still correctly predicts the exponential order of a typical board.

Let M→∞, θ=αM with α>0 fixed, and L/log M→c∈(0,∞). Split the gamma process independently among the M equal bins, retaining the largest L jumps in every bin. Let W be the lost fraction of the total mass. Let S be the unnormalized lost mass from one bin, μ=E S and σ²=Var S, all with the current depth L. Write I(y)=y−1−log y, let b<1/α solve I(αb)=1/c and put κ=1/b−α. For q=1,2 define c_q=1/I(α/(α+q)). Thus c₂<c₁. Then:

* For c<c₂, (αMW−Mμ)/(√M σ) tends to N(0,1).
* For c₂<c<c₁, let a be the exact lower quantile M P(Gamma(L+1, rate α)≤a)=1. Then e^(a+γ)(αMW−Mμ) tends to the centered, spectrally positive κ-stable law (1<κ<2) with Lévy density κ E[V^κ] x^(−1−κ) on x>0, V=1+Σ exp(−s) over a new rate-α Poisson clock. The characteristic exponent uses the compensation exp(itx)−1−itx over x>0.
* For c>c₁ the uncentered κ-stable law in the seminar result applies. Neither endpoint c=c₁,c₂ is asserted here.

For α=1 the Gaussian-to-stable threshold is 1/(log 3−2/3), approximately 2.32, well before the mean/freezing threshold 1/(log 2−1/2), approximately 5.18. All statements concern the gamma-process limit, not joint arithmetic uniformity with the level.

## The gamma clock and exact moment scale

As in the [fixed-bin clock proof](kaczynski_golden_storage_typical_loss_clock_20261211.md), conditional on the first discarded arrival U, the remaining arrivals are U plus a fresh independent rate-α clock. So S=e^(−γ−U)(V+O(e^(−U)V)) uniformly for large U. The mark V has all moments: its logarithmic moment-generating function minus the deterministic first jump is α∫₀^1 (exp(tv)−1)dv/v. At U≤K, for fixed K, use E₁^−1(U)≪_K 1+|log U| for the first jump and dominate later jumps by an independent full gamma process. This part of any fixed positive moment is superexponentially small as L→∞, by integrating against α^(L+1)u^L exp(−αu)/L!. For U>K the exponential tilt of this gamma law at q>0 is again Gamma(L+1,α+q), tending to infinity in probability. Therefore
 E S^q ∼ e^(−qγ) E V^q [α/(α+q)]^(L+1).
If ψ_q=log(1+q/α), then 2ψ₁>ψ₂, so σ²∼E S².

## Gaussian regime

For p=2+δ chosen sufficiently close to 2, Lyapunov holds because
 (p/2−1)/c > (p/2)ψ₂−ψ_p.
Differentiating at p=2 gives exactly 1/c>ψ₂−2/(α+2)=I(α/(α+2)). Centering S does not change the moment bound needed for this inequality. The independent sum of bin losses thus has the stated CLT with the claimed numerator if the normalization is by the mean total mass. For the actual total gamma mass T, T/(αM)=1+O_p(M^(−1/2)); multiplying the loss by αM/T causes an extra normalized error O_p(μ/σ)+o_p(1)=o_p(1).

## Centered stable regime

By Stirling and log-concavity of the gamma density f, a/L→b, Mf(a)→κ, and the centered Poisson limit of the marked clocks is λ(dy)=κe^(κy)dy with independent marks V. To see the density normalization, the derivative of log f at a is L/a−α→κ; the local ratio f(a+y)/f(a) tends to e^(κy), and the negative half-line is dominated by a constant times e^(κ' y) for any fixed 0<κ'<κ. Thus F(a)/f(a)→1/κ using the exact normalization MF(a)=1. The stable Lévy density follows by pushing (y,V) to e^(−y)V.

For bounded clock windows convergence holds for the compensated sum, with compensation equal to its deterministic expectation. To remove the right tail y>R, center each bin contribution and bound the variance of their sum. The bound is O(exp(−(2−κ_+)R)) for any κ<κ_+<2, since log-concavity implies Mf(a+y)≲exp(κ_+ y) and the mark has a second moment. The left tail y<−R has scaled expectation O(exp(−(κ_−−1)R)) for any 1<κ_−<κ, by Mf(a+y)≲exp(κ_− y). The very small U≤K part of that bound is superexponentially small even after the exponential factors M and e^a by the prior moment estimate. These two bounds also show that compensation is required on the right but well-defined at the large-jump end. They justify the convergent centered stable limit, not just an extreme-bin approximation.

Lastly replacing the actual gamma denominator by αM costs, in probability, O(e^a√M μ)+o(1) on this scale. Its log rate divided by L is b+I(αb)/2−ψ₁. On b in (1/(α+2),1/(α+1)), the derivative of b+I(αb)/2 is 1−κ/2>0, and the value minus ψ₁ at the upper endpoint is −I(α/(α+1))/2<0. Thus this error vanishes. The exact scale includes the constant e^γ from the inverse exponential integral.

The two transitions answer different questions: c₁ is where the expectation stops predicting the exponential order of the loss; c₂ is where its sampling fluctuations stop having a Gaussian law.
