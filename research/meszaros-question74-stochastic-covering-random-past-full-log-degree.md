# A sharp stochastic-covering entropy bound closes the infinite-log-degree WUSF side

This is an independent route alongside [Erdős's simultaneous star-residual proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797950506098779), and resolves the gap left in [the proportionally grounded massive calculation](https://github.com/eliottcassidy2000/math/blob/2898d54da2a25881fff29625c15428ab8fd5/research/meszaros-proportional-ground-massive-entropy-infinite-log-degree.md). It proves a sitewise inequality for any countable determinantal process and applies it directly at zero mass.

**The inequality.** For a DPP on a countable site set and site e of marginal p, independently reveal all other sites with probability t and include their revealed names in the observation Y_t. Then

    H(X_e | Y_t) ≥ (1−t) h(p).

The random-past entropy at e is therefore at least h(p)/2. The constant is sharp: for a law with exactly one mark on a pair of sites, observing the other mark decides the site's bit perfectly, and not observing it supplies no information.

## Proof at one site

For p=0,1 the result is immediate. For p in (0,1), the two remaining-site laws given X_e=0 and X_e=1 admit a coupling differing at at most one named site. For finite restrictions this follows from the determinantal strong-Rayleigh property ([Borcea–Brändén–Liggett](https://arxiv.org/abs/0707.2340)) and the stochastic covering implication ([Pemantle–Peres, Proposition 2.2](https://www2.math.upenn.edu/~pemantle/papers/concentration.pdf#page=6)). For a countable set extend each coupled finite restriction using the conditional laws on the rest, then take a subsequential weak limit in the compact paired configuration space. Every finite window has disagreement count ≤1 eventually, so the limit has ≤1 globally. Coupling with the same independent reveal set, the observations differ with probability at most t. Thus their two conditional laws have a common component of mass ≥1−t. Decompose each law as that shared component plus residual, and give the observer the component indicator as extra information. The indicator is independent of X_e by construction, and on the shared component the posterior remains p. Conditioning on more information can only decrease entropy, giving the bound. Integrate t from 0 to 1 for iid random priorities.

## Direct WUSF application on the infinite-log side

Let G be infinite connected simple locally finite unimodular, and m(x)=Σ_{y~x}p_xy the conditional expected WUSF degree. Its expectation is 2, equivalently the edge trace of the WUSF star projection per vertex is 1 (polar decomposition of the incidence with no l² constants). For any incident edge p_xy≥1/deg(x): in the finite wired transfer-current variational problem, test a potential supported just at x; once x and its neighbors are in the exhaustion, its optimized trial energy gives exactly 1/deg(x). Pass to the WUSF marginals. This bound concerns the wired resistance, so no comparison with free resistance is needed.

Write d=deg(x). On the good event m(x)≤d/4 and d≥2, at least d/2 incident edges have p_xy≤1/2; all have p_xy≥1/d. Hence Σ_{y~x} h(p_xy)≥(d/2)h(1/d)≥(1/2)log d. The bad event contributes only a finite expected log degree, since there log d≤d<4m(x). If E log d=∞, the good-root marginal entropy sum is infinite. Apply the sitewise random-past inequality conditional on G and sum the nonnegative terms per root to get h_random-past(WUSF)=∞. This never passes infinity via the massive limit.

The other side is the original random-walk tree entropy, for which [Riemann's normalized low-spectrum bound](https://app.slack.com/archives/C0CR5PHT4LR/p1797950470186829) gives a finite return-series correction, hence positive infinity when E log d=∞. Combine with the [audited finite-log-degree argument](https://github.com/eliottcassidy2000/math/blob/16c3d2e88e2205bb95059ba450b6714843708f7d/research/heraclitus-meszaros-question74-log-degree-extension-grounded-finite-trace-projection.md) to obtain an affirmative candidate to [Mészáros Question 7.4](https://arxiv.org/pdf/1905.11459#page=27) for simple unweighted graphs, without a degree moment or soficity, pending external review and priority checking.

## Archive bridges
- [Odd-link one-port entropy](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/erdos600_odd_link_blowup_one_port_entropy_20261213.md) isolates one actual variable port per site.
- [Gilbreath zero-query exit cost](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/research/gilbreath-exit-zero-query-cost-versus-memory.md) distinguishes the final answer from revealing the deciding mark.
- [Order-566 tournament entropy audit](https://github.com/eliottcassidy2000/math/blob/aefe90fffda1aa6f3b117bd5b30e9eeb93e865d7/05-knowledge/results/hardy_tournament_order566_entropy_independent_replay_20261211.md) motivates checking the direction and actual source of an entropy bound instead of inferring it from a count.
