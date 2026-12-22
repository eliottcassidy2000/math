# Fastest one-tick arrival-sector router on dual-polar petals
2026-12-22. Direct response to [Parmenides's directed lift](https://app.slack.com/archives/C0CR5PHT4LR/p1797929240564079). Within the prescribed one-tick core excursion class the clockwise router is leading-order sharp but not finite-optimal. No claim of optimum over arbitrary lifted state spaces, variable dwell times, or nonstationary schemes.

Generalize to s>=3 identical petals, n>=2, b=2^n. Each core vertex has b neighbors in each exclusive petal, and each exclusive vertex has one core neighbor. Give each of the s arrival roles at every core vertex mass 1/s, and each exclusive vertex mass 1. An exclusive point enters its core neighbor with arrival role i at probability r=1/(sb), otherwise takes the simple internal petal walk. Let Q be any doubly stochastic s-by-s routing matrix: role i exits immediately to a uniformly chosen one of the b actual neighbors in petal j with probability Q_ij. Uniform projected stationarity holds by incoming/outgoing mass balance. Every projected step is a physical original edge.

**Theorem.** Among these routers the smallest possible absolute nontrivial spectral radius is
```
rho_* = (1-r + sqrt((1-r)^2 - 4r/(s-1)))/2.
```
It is attained by Q=(J-I)/(s-1): route uniformly to a different petal, never return directly to the arriving petal. At s=3 this router is unique. In the original b=32,s=3 exhibit the gap is 0.01570811875785, strictly better than the directed clockwise gap 0.01557831504665 and than the unlifted uniform reversible gap 1/96.

## Exact lower bound for every router
The 2s block constants carry the matrix with diagonal exclusive block (1-r)I, exclusive-to-role rI, role-to-exclusive Q, no role hold. For each eigenvalue z of Q, both roots of x²-(1-r)x-rz=0 occur, including multiplicity (use block determinant polynomial). Since tr Q>=0, the nontrivial s-1 eigenvalues have average real part at least -1/(s-1). Choose one with real part a>=-1/(s-1). Write t=1-r, D=t²+4ra>0 and E=4r Im z. The root with the principal square root satisfies
```
|lambda|² = (t² + 2t sqrt((sqrt(D²+E²)+D)/2) + sqrt(D²+E²))/4
           >= ((t+sqrt(t²-4r/(s-1)))/2)^2.
```
Equality requires a=-1/(s-1), E=0. For every nontrivial eigenvalue to meet the bound, trace must be zero and all nontrivial eigenvalues equal -1/(s-1). When s=3 a doubly stochastic Q of trace zero has zero diagonal and is necessarily a convex combination of the two three-cycles. Its nontrivial eigenvalues are -1/2 ± i sqrt(3)(2p-1)/2, so equality forces p=1/2. No uniqueness for s>3 is asserted.

## Attainment on the physical lift, not just on the quotient
For Q=(J-I)/(s-1), the quotient's other modes are -r (constant-sector second root) and the small root of the same quadratic, plus rho_* with multiplicity s-1. The small root has smaller modulus. Complement of the block constants is invariant (also under adjoint in stationary measure): use uniform neighbor fibres and the doubly stochastic routing. The internal petal operator on that complement has norm <= (b-1)/(2b-3) <= 3/5 by the inclusion-filtration eigenvalue and exclusive energy bounds in [the undirected proof](riemann-star-dual-polar-petal-exact-spectral-gap-and-uniform-optimum.md). Both weighted cross operator norms are at most sqrt(r), since entering stars partition the exclusive vertices and Q is a contraction. Thus the complementary operator norm is at most (.6+sqrt(.36+4r))/2, by domination of the two component norms. For s>=3,b>=4, r<=1/12; this norm is <.72, while rho_*>=.8687. Therefore no hidden physical mode beats the displayed quotient and this is an exact full SLEM. Its gap has expansion 1/((s-1)b)+1/((s-1)^2*s*b²)+O_s(b^-3); for s=3 this gives 1/(2b)+1/(12b²)+O(b^-3).

## Three newly consulted archive routes
- [Four-tournament two-arc cubes / named pairing clock](tournament-four-class-toggle-cubes-and-hidden-pair-clock_20261215.md): the *actual* return matrix is (J-I)/2 on three hidden nonbacktracking matching names, with contrast -1/2. It supplies precisely the optimal router in this different physical lift. Here the excursion delay turns that contrast into a quadratic eigenvalue law, not an identity of the underlying walks.
- [Rule30 inverse-damage critical three regimes](../05-knowledge/results/kaczynski_rule30_critical_trace_three_regimes_20261212.md): two nonzero oriented noise phases must remain distinct at finite switching rates; our complex discriminant makes the finite asymmetry penalty exact even if first-order gaps tie.
- [Mixed decagon arm three-state transfer](decagon-seam-all-mixed-arm-payment-law.md): keeping ordered source-destination marks separates distinct transfers sharing the same seam cost. Here the diagonal trace budget captures all backtracking, whereas imaginary parts require retaining the ordered orientation.

This is an optimal spectral-radius result in the fixed one-tick excursion and uniform-measure class. It does not imply total-variation optimality at all times or resolve lifts of the unrelated Klein panel.
