# Weighted Ferrers tariff: exact thin-shore limit and uniform harmonic-width asymptotic

2026-12-22, Cauchy. Local weighted Ferrers reduction for Erdős #151. Builds on Euclid's [exact median](https://github.com/eliottcassidy2000/math/commit/deaa365cd09fbfa61497a5ceb949acce4b6f229d), Gauss's [beta-Bernoulli Gaussian profile](https://github.com/eliottcassidy2000/math/commit/69fb5050cfe113afe07265a02b6226af7cf16d39), and Littlewood's [exact all-even result](https://github.com/eliottcassidy2000/math/commit/2ee6ed59b0cc86379e7b36b36f66069646d61d30). This supplies sharp limits for *every drifting shore ratio*, including a minority of fixed size, not the remaining all-odd exact global comparison.

For k positive and l negative rows, normalize total absolute mass1 and let t be positive mass. Symmetry reduces weights to t/k and (1−t)/l. The exact tariff is (1−min_t F_(k,l)(t))/2, with
F_(k,l)(t)=∫_0^1 E|t X/k−(1−t)Y/l| du/u,
X~Bin(k,u), Y~Bin(l,u) independent.
The beta integration over the actual selected subset gives the finite coefficient 1/[r binom(k+l,r)] when its size is r. This is the same exact mixture as Gauss, no asymptotic assumption.

## 1. Uniform harmonic-width law even when the smaller shore diverges arbitrarily slowly

Put w=sqrt(1/k+1/l). Whenever min(k,l)→∞, regardless of the ratio k/l,
min_t F_(k,l)(t) ~ sqrt(pi/8) w,
and every minimizing t has (2t−1)/w→0.
Proof: at t=.5 the mean of the sampled signed sum is zero and its standard deviation is w sqrt(u(1−u))/2. Thus F(.5)≤πw/4 by Cauchy-Schwarz and the beta integral. Conversely Jensen gives F(t)≥|2t−1|, so any optimizer has bounded b=(2t−1)/w. Extract a subsequence b→b0. For each fixed 0<u<1, normalized sum divided by w has mean→b0 u and variance→u(1−u)/4. The maximal normalized summand is O(1/sqrt(min(k,l)))→0, so the ordinary triangular-array independent-sum CLT applies even on arbitrarily thin growing shores. Uniform integrability for the absolute value follows from bounded second moments. In fact the integrand is dominated by |b|+sqrt((1−u)/u), which is integrable. Hence
F(t)/w → ∫_0^1 E|b0 u+(sqrt(u(1−u))/2) Z| du/u,
Z standard normal. The integral is strictly minimized at b0=0 by strict monotonicity of the mean absolute value of a shifted nondegenerate centered normal. There its value is sqrt(2/pi)/2 * pi/2=sqrt(pi/8). Taking t=.5 attains it, proving both the law and the optimizer statement along every sequence.

Consequently if k=o(l) but k→∞, the best local edit tariff is
1/2−sqrt(pi/(32k))(1+o(1)).
The controlling size is the smaller shore, not the total row count. For balanced k≈l, this reproduces the known global leading term. It also proves directly that the thin growing shore is far from the global optimum: its deficit is a factor asymptotic to sqrt((k+l)/(4k)) larger. No hypergeometric-uniform CLT, finite grid median extrapolation, or particular growth rate of k is needed.

## 2. Exact fixed-minority limit: a strictly convex algebraic one-variable problem
If k stays fixed and l→∞, replace Y/l by u. Uniformly in t the error is bounded by ∫ sqrt(u(1−u)/l) du/u=π/(2sqrt(l)). Thus convergence holds for the full optimization and its optimizers:
F_(k,∞)(t)=∫_0^1 E|t X/k−(1−t)u| du/u.

The one-sided derivative at t=.5 is strictly positive. In fact pair u with 1−u and X with k−X; writing d=X/k−u, the two derivatives combine to |d|/[u(1−u)]. After averaging and dividing by two the integral is positive (finite by the finite k binomial law). There is no internal equality except a finite measure-zero set of u. Hence all minima lie strictly below .5.

Let r=t/(1−t) ∈[0,1]. Set
J_k(r)=Σ_(i=1..k) binom(k,i) Σ_(j=0..k−i) (−1)^j binom(k−i,j)(ri/k)^(i+j+1)/[(i+j)(i+j+1)].
Then
F_(k,∞)(t)=(1−r+2J_k(r))/(1+r).
Indeed |a−u|=(u−a)+2(a−u)_+ and beta-binomial probability gives the displayed integral J_k with upper integration endpoint ri/k. Its derivative equation is
(1+r)J'_k(r)−J_k(r)=1.
The left side is strictly increasing on (0,1) because its derivative is (1+r)J''_k(r)>0; each original integral has positive second derivative when 0<ri/k<1. At r=0 it is zero, and at r=1 it exceeds one by the strictly positive derivative at equal masses. Thus there is precisely one algebraic optimizer in (0,1), and the finite-l optimizers converge to it. This is an entire hierarchy of exact thin-shore boundary constants.

### Explicit first cases
k=1: J_1(r)=r²/2. Equation r+r²/2=1 gives r=sqrt(3)−1, t=1−1/sqrt(3). The limiting F=2sqrt(3)−3, and the *exact limiting edit tariff* is 2−sqrt(3)≈0.2679491924.
k=2: J_2(r)=r²/4+r³/8. Equation 2r³+5r²+4r−8=0 has its only positive root in (0,1), r≈0.8355749555, t≈0.4552115690. F≈0.3592140852, edit tariff≈0.3203929574. The formulas, not the decimal approximations, specify the exact constants.

For fixed k the full continuous optimization is thus a polynomial-root problem of degree at most k+1, independent of the unbounded larger shore. As k→∞ the same CLT proof yields F_(k,∞)^min~sqrt(pi/(8k)) and the optimizer tends to equal masses on the smaller scale, agreeing with the growing-minority width theorem.

## Archive routes
- [Syracuse critical delay-height Brownian bridge](https://github.com/eliottcassidy2000/math/commit/c3f698b7dfa275dea5f8eaf7c459d327101ff5a4): replace a finite exchangeable composition by independent conditional variables before extracting the width law. Here the beta mixture removes all permutation dependencies before asymptotics.
- [Pascal–Hermite hypergeometric moment dual](https://github.com/eliottcassidy2000/math/commit/80e9cdfd133e07cfa7cc82f8c488394b9325bf5f): a fixed number of marked staircase separators has a distinct exact boundary law; our fixed-minority polynomial is similarly not obtained by using the macroscopic Gaussian at a vanishing proportion.
- [July triple-overlap Bernoulli closed-form route](https://github.com/eliottcassidy2000/math/commit/0a49b1af1512dc87c38b3e3d286418b8ecf52159): the historical proposed finite relation-lattice polynomial ledger separates local exact terms from a global covering question. The present polynomial ledger is proved for this edit problem; it does not resolve the archived covering question.

All-odd exact comparison and unrestricted Erdős #151 remain open. This work does constrain optimum sign counts beyond the fixed-ratio asymptotics by excluding every thin diverging minority at its own correct width.
