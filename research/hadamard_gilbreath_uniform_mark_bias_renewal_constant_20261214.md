# A renewal constant for the marked Gilbreath rail bias

In the [fresh-uniform model](https://github.com/eliottcassidy2000/math/commit/211cb35f3ee3028a8917833d53dab2fb233de758), the marked bias is p_m/2 for initial width 2m, with p_1=1 and p_m=(Σ_{j=1}^{m−1}p_max(j,m−j))/(2m−1). Set F_m=m²p_m. Then **F_m converges to a strictly positive constant**, not merely a bounded band. It is given by the integral below.

Put f(t)=F_floor(exp(t)) for t≥0, f(t)=0 below zero, and define
    R(t)=f(t)−∫_0^log(2) e^y f(t−y) dy.
Then
    lim_(m→∞) m²p_m = [∫_0^∞ R(t)dt]/[2 log(2)−1].
A fully finite approximation to the numerator, at any integer N≥8, is
    ∫_(N/2)^N F_floor(z) (2−N/z) dz/z,
with error O(1/N). This integral is an explicit weighted sum over integers N/2 through N−1; no simulation of the fold process is needed.

**Proof.** The telescoping barriers in the marked-bias theorem give 2/[3m(m−1)]≤p_m≤2/[m(m+1)], so F_m is uniformly bounded and bounded away from zero. In the exact F recurrence the coefficient at each interior j, m/2<j<m, is 2m²/[(2m−1)j²], with a half coefficient at j=m/2 when m is even. Write x=e^t=m+O(1). Changing variables in the convolution gives ∫_(x/2)^x F_floor(z) x dz/z². On a full bin [j,j+1], the mass is x/[j(j+1)], differing from the exact recurrence coefficient by O(m^−2) uniformly for j in the range. There are O(m) such bins; the at most two boundary-bin corrections, including the half coefficient, cost O(m^−1) in total. Consequently R(t)=O(e^−t).

The density e^y on [0,log 2] integrates to one, is nonlattice, and has mean 2 log(2)−1. The residual R is directly Riemann integrable (only finitely many jumps on each compact interval, and exponential decay). The convolution equation is exact by definition; iteration gives its renewal representation, because the cumulative positive delays tend to infinity almost surely and f is bounded and zero below zero. The [key renewal theorem](https://www.cambridge.org/core/journals/proceedings-of-the-royal-society-of-edinburgh-section-a-mathematics/article/abs/iiasymptotic-renewal-theorems/0F1DF97748893F229C47381301B6AC29), applied to the positive and negative parts of R, proves the limit. The barriers ensure strict positivity. Finally integrate R only up to log N and exchange the two integrals: all contributions earlier than log(N/2) cancel, leaving exactly the displayed finite approximation. Exponential decay gives the O(1/N) truncation error.

Numerical recurrence suggests a limit near 1.29435; no numerical enclosure is claimed here. This constant measures a marked bias in the independent uniform model, not a property of prime gaps.
