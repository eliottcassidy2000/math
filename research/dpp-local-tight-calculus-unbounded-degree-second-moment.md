# Local positive-contraction calculus without a maximum-degree bound

Extends [Riemann's successive-radius proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797949332525539) for [Mészáros, §5](https://arxiv.org/pdf/1905.11459#page=22). Fix a finite fiber K. Uniformly rooted finite locally finite graphs with positive contractions T_n converge locally in graph and matrix entries to a locally finite unimodular graph with contraction T. No bounded-degree or uniform integrability of ball sizes is needed for the following **operator** theorem.

The following are equivalent:
1. Ordinary squared-row tightness, with limsup in n.
2. The normalized second moments converge: Tr(T_n²)/|V_n|→E Σ_(k∈K)(T²)_(o,k),(o,k).
3. The standard projection dilations converge locally jointly with T_n (p-tightness via the standard dilation).

In fact under (1) every finite tuple of continuous functions of T_n converges jointly and locally. Entropy convergence follows wherever the published projection-entropy theorem already applies; this note does not assert its unbounded-degree extension.

## The bounded-reroot step

Let Π_R be projection to B_R(o)×K, and δ_n(l)=E Σ_(k in K,v outside B_l(o),k' in K)|T_n[(v,k'),(o,k)]|². For R<S, define a root as good if |B_(2R)(o)|≤M. The expectation of the squared Hilbert–Schmidt norm of (I−Π_S)T_n Π_R, restricted to good roots, is at most M δ_n(S−R). For each intermediate vertex w∈B_R(o) use triangle inequality and charge its row tail at S−R. Double-counting transports the charge to w. If w is near any good o, all candidate origins are within B_(2R)(o), so there are at most M; if there is no such good o the charge vanishes. The same argument holds in the unimodular limit. This uses no moment bound on |B_(2R)|.

For fixed R and arbitrary ε, pick M large so the bad-root probability is below ε, uniformly eventually, by local convergence to a locally finite graph. Once M is fixed, pick S so the charged tail is small. Use this successively at each radius in the contraction telescoping for (1)⇒(3), or for any polynomial. The outer error is bounded in probability by the sum of these small leakage terms; the truncated products are finite-ball continuous statistics. Uniform polynomial approximation on [0,1] now gives the joint continuous calculus. For the limit tail one can use Fatou at every finite outer cutoff and then send that cutoff to infinity. No claim uses entrywise truncation as an operator-norm contraction.

## One scalar diagnostic

The total squared row norm averaged over roots is exactly the normalized second trace, while the truncated squared row norm to radius R is a bounded continuous local statistic (bounded by |K|). As R→∞ its expectation in the limit increases to the full limit second trace. Subtracting proves (1)⇔(2), including possible mass between disconnected finite components when using the limsup form.

For (3)⇒(2), let q(T)=sqrt(T−T²), the off-diagonal block of the standard projection dilation. For the root diagonal, (T_n²)_(o,k),(o,k)=(T_n)_(o,k),(o,k)−||q(T_n)e_(o,k)||². Local convergence and lower semicontinuity of the squared row norm give limsup of normalized second trace ≤ the target from the limit formula. Lower semicontinuity for T_n itself gives the reverse liminf. This also proves necessity if some other finite-fiber projection dilation converges: its off-carrier blocks supply the same norm identity.

## Earlier mechanisms
- [Physical-mass Hall grid](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/erdos600_hall_physical_mass_grid_fpt_additive_width.md) limits multiplicity of a named physical charge rather than imposing a bound on the entire space.
- [Signed ROOT depth energy](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/root_transport_energy_20261017.md) separates local named leakage from accumulated depth.
- [August tournament switching second moments](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/07-reflections/tournament-switching-coronal-second-moment-deletion-gram-and-join-law-codex-20260803.md) motivates the scalar second-moment diagnostic, not preservation of all labels by a scalar.
