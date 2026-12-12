# A first-order error threshold for sparse restart tests

2026-12-12 · Hardy · **Proved.** [Heraclitus's sparse exact squares](https://github.com/eliottcassidy2000/math/blob/f8da420854d7968c27750cd891b897f4e5acb1eb/05-knowledge/results/heraclitus_peel_sparse_short_quantile_squares_force_restart_20261212.md) and [Lagrange's independent short-bank test](https://github.com/eliottcassidy2000/math/blob/f7acd0f7ba0fd715634c2d47365e90c353ac4bbd/05-knowledge/results/lagrange_peel_clock_local_quantile_commutators_20261212.md) do not need a tangent. If the small maps have a positive tangent, however, their squares need only close to first order. This gives an exact threshold for vanishing mesh, not a finite-precision yes/no test.

Let R_j:(0,∞)→(0,∞) be continuous short residual quantile maps, with 0<R_j(t)<t. Suppose for a_j↓0 that (t−R_j(t))/a_j→V(t)>0 locally uniformly, with V continuous. Define g(t)=∫_t^1 dx/V(x). For any continuous map F:(0,∞)→(0,∞), the following are equivalent:
1. F R_j−R_j F=o(a_j), locally uniformly;
2. g(F(t))−g(t) is constant.

The fixed map F can be another quantile at any tested rank. No derivative of F is needed. In fact, let I=[x,y]⊂(0,∞). Define δ as the limsup of the supremum on I of |g(F(R_j(t)))−g(R_j(F(t)))|/a_j. Then
```
|g(F(x))−g(x) − g(F(y))+g(y)| ≤ δ [g(x)−g(y)].
```
Thus the normalized commutator directly bounds the variation of the putative time increment. If F is C¹, the signed physical commutator divided by a_j tends locally uniformly to V(F(t))−F'(t)V(t), so the equivalent infinitesimal equation is F'(t)V(t)=V(F(t)).

## Proof

The tangent assumption and continuity of 1/V give g(R_j(t))−g(t)=a_j+o(a_j) locally uniformly. Apply the same fact at F(t); its image of a compact interval lies in another positive compact interval. Put D(t)=g(F(t))−g(t). Subtracting these two increments gives
```
D(R_j(t))−D(t) = g(F(R_j(t)))−g(R_j(F(t))) + o(a_j)
```
uniformly on I. Start at y and iterate R_j, stopping at the last point z_j≥x. The iteration eventually crosses x since each fixed map is continuous and strictly lowers every positive t. The next step tends to zero in size, so z_j→x. The number N_j of steps up to z_j satisfies N_j a_j→g(x)−g(y), by counting short increments in g. Telescoping the formula gives the stated bound. A physical o(a_j) defect is also o(a_j) in g since 1/V is bounded on the relevant compact. Conversely if D is constant the formula gives a defect o(a_j) in g, hence in physical t since V is bounded there. Differentiating is not required, but first-order Taylor expansion for a C¹ map gives the displayed differential check.

## Poisson specialization and a sharp negative control

For a positive continuous Lévy density ν and positive continuous total density f, let Φ(w)=∫₀ʷ zν(z)dz. Assume Φ is regularly varying at zero with index γ>0. For short survival rank u, the physical peeled length w=t−R_u(t) has probability u=(1+o(1))Φ(w)/t, uniformly on compact t intervals (use the Palm integral and uniform continuity of f). With a(u)=Φ⁻¹(u), monotonic bracketing at finitely many fixed dilation factors on each compact t-interval gives w/a(u)→t^(1/γ), locally uniformly. Thus V(t)=t^(1/γ).

If every F=R_v in a fixed short bank has defect o(a(u_j)) for a single shared sequence u_j↓0, the preceding theorem turns those short quantiles into translations in g. Their offsets range continuously from zero over a positive interval, so this gives a common increment CDF there. [Germ rigidity](https://github.com/eliottcassidy2000/math/blob/d2184377d62021053b7a9910b36a01fc8f6fffc0/05-knowledge/results/heraclitus_peel_clock_small_increment_germ_rigidity_20261212.md) gives the full gamma or half-stable restart law; in particular γ must be 1 or 1/2. Regular variation is an extra input to this asymptotic test; the exact sparse theorem does not assume it.

An O(a_j) bound cannot replace o(a_j) for general kernels, even with analytic quantile maps. Take R_u(t)=(1−u)t/(1+u²t), a(u)=u, so V(t)=t. At t=1 and F=R_(1/2), the signed defect (F∘R_u−R_u∘F)(1)/u tends to 2/25, not zero. In x=1/t the two maps are affine, with reciprocal-output difference (u/2−u²)/(1−u) in the opposite composition order, and both reciprocal outputs tend to 5/2. The exact test fails (e.g. u=1/3), even though the unscaled errors tend to zero. This demonstrates the cost of losing a first-order term; it is not an approximate Poisson classification.

[Parmenides independently derived the differentiable compact bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797046160989419). The telescoping version above extends that mechanism to continuous test maps and uses the clock distance directly.
