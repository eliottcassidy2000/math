# Neutral connected marks in a noisy latent ranking

Give the n vertices independent uniform ranks in [0,1]. Higher rank wins, independently reversed on each edge with probability δ. Set q=1-2δ. Fix a connected simple mark F on h≥2 named vertices and let d=h-1. Write p_F(n,δ) for the probability that all the marked edges are individually neutral in the same board: each reversal alone preserves the multiset of scores.

Let g_q(F) be the compatibility probability in the induced noisy rank tournament on the h marked sites alone. Compatibility means the oriented edges of F admit an integer height assignment with tail one above head. No magnitudes of the ranks are needed to evaluate g_q(F), only their order. Write P for orthogonal projection onto the zero-sum plane in R^h.

**Fixed noise (0<δ<1/2):**

    n^d p_F(n,δ) -> q^(-d) g_q(F).

**Weak bias (q=q_n, sqrt(n) q_n -> b≥0):**

    n^(d/2) p_F(n,δ_n) ->
      g_0(F) (2/pi)^(d/2) / sqrt(h)
      times integral_[0,1]^h exp(-2 b^2 ||P r||^2) dr.

All tree marks on h sites have g_q=1 at every q, so at leading order they are indistinguishable in both windows. Non-tree marks can differ. For a marked four-cycle the exact weight is

    g_q(C4) = 3/8 + q^2/6 + q^4/8.

No near-noiseless multivertex asymptotic or subleading tree correction is asserted here.

## Conditioning and lattice normalization

Condition on the marked ranks r and all internal orientations. For a compatible orientation, the test prescribes one bounded target for the zero-sum projection of the exterior score vector (height minus internal scores). It is a point of the projected integer lattice P Z^h. The covolume is 1/sqrt(h): the projected first h-1 unit vectors have Gram matrix I-J/h, determinant 1/h.

Write Z for the h win indicators against one unmarked vertex. Conditional on its own rank and on r, its entries are independent, with probabilities δ or 1-δ. After averaging that rank, exterior vertices are still independent copies of Z. We have E[PZ]=q Pr. At a common marked rank r=t1, the conditional exterior win probabilities are the same across sites, so the random common mean disappears under P; the projected covariance is δ(1-δ) times the identity on the plane. At q tending to zero it converges uniformly in r to one quarter the identity.

For noise bounded away from zero the lattice local limit theorem is uniform over the compact family of these increment laws, for bounded normalized displacements. One direct proof Fourier-inverts on the projected lattice: every binary pattern has probability at least a fixed positive constant, so the characteristic function is uniformly bounded away from modulus one off a fixed neighborhood of the trivial character, and the Taylor expansion there has a uniform positive Gaussian covariance and bounded higher terms. This also gives a uniform O(n^(-d/2)) bound on point probabilities. At fixed q>0 the probability of a bounded target is in fact O(n^(-d/2) exp(-c n ||Pr||^2)). For the latter, split the exterior sum in two; at least one half must deviate from its mean by at least half the required displacement. Bound that half by Hoeffding and take the supremum point probability for the other half, then interchange their roles. Bounded target shifts can be absorbed into the constant.

In the weak-bias window the local limit for r fixed, then dominated convergence, gives the second formula. Internal compatibility converges to the fair orientation law. For fixed q change coordinates r=t1+z/sqrt(n) with z in the zero-sum plane; the rank volume element is sqrt(h) n^(-d/2) dt dz. The local limit contributes the factor n^(-d/2)/sqrt(h) and a d-dimensional Gaussian density evaluated at qz. The tail bound permits integrating over the entire plane as n grows, and t has total length one in the limit. The radially symmetric Gaussian allocates equal mass to every strict ordering of z, so the internal compatibility averages to g_q(F). Its integrated density is q^(-d); the lattice and rank-volume factors cancel.

For C4, write the signed edge directions around the cycle as s1,...,s4. The balance indicator is 3/8-(sum_{i<j} si sj)/8+(s1 s2 s3 s4)3/8. For unperturbed ranks adjacent signs have expectation of the product -1/3, opposite signs are independent, and the full product has expectation 1/3 (16 of the 24 rank orders have two ascents around the cycle). Independent reversals multiply the pair and fourth moments by q^2 and q^4 respectively.

At h=2 these formulas recover the [peer's fixed- and weak-bias laws](https://github.com/eliottcassidy2000/each-problem/commit/862ac8b0650af2367bf7666d4de2e3029d82584e): in the weak-bias integral ||Pr||^2=(r1-r2)^2/2. They complement the [one-mark tree correction in the independent model](https://github.com/eliottcassidy2000/each-problem/commit/f0cf435c283af9ac8b2099c0180f114738b47717), which does see tree shape at the next order.
