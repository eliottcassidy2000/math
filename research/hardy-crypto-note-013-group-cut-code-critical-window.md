# Cyclic 48/223 — 000013: exact group-valued cut-code noise and the critical window
Source: [pinned VRF overview](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000013-pq-vrf/README.md), random-output context only. Independent graph probability, not a VRF, randomness test, or attack.

## All finite abelian palettes
On any connected graph with n vertices, assign independent labels X_i in a finite abelian palette H of order q, distributions mu_i. Read oriented differences X_v-X_u. Its image is the cut code (gradient group), not the full edge cube. The kernel on vertex labels is the diagonal translation group, so the uniform cut code U is the image of uniform vertex assignments.
For a cut represented by x, its density relative to U is
    f(x)=(1/q) sum_{g in H} product_i q mu_i(x_i+g).
Hence the EXACT chi-square divergence is
    chi²(P||U)+1=(1/q)sum_{h in H} product_i [q sum_a mu_i(a)mu_i(a+h)].
Proof: average f^2 over uniform independent vertex labels (equivalent to uniform cuts); each pair of translations has a difference h and the factors separate across i. There are q pairs per h. For disconnected graphs, the cut law factors by components and the chi-square-plus-one factors multiply. This does not depend on graph cycles once the connected partition is fixed; they only impose the ambient support equations.

## Exact weak-bias phase
For a common bias delta toward one palette point, mu(0)=(1+(q-1)delta)/q and others (1-delta)/q, the formula is
    chi²+1 = ((1+(q-1)delta²)^n+(q-1)(1-delta²)^n)/q.
When delta=c/sqrt(n), this tends to [exp((q-1)c²)+(q-1)exp(-c²)]/q. The total variation limit is exactly
    (1/2) E | exp(-(q-1)c²/2) (1/q)sum_g exp(c Z_g) - 1 |,
where Z is a centered q-dimensional Gaussian with covariance qI-J. Under U choose independent uniform representative labels, so counts C_g are multinomial. The vector (q C_g-n)/sqrt(n) converges to Z. Each translation term's logarithm is c Z_g-(q-1)c²/2+o_P(1) by Taylor expansion. Bounded second moment from the exact chi-square formula gives uniform integrability and hence convergence of TV.
As c→0 the limit is c²/4 E|ChiSquare(q-1)-(q-1)|+O(|c|³); the linear term cancels identically since sum Z_g=0. Thus global-shift forgetting changes a linear weak-bias signal into a quadratic one.
For q=2, use Z_0=-Z_1 standard Gaussian. The density is e^(-c²/2) cosh(cZ_0). For c≠0 let a=arcosh(exp(c²/2))/|c|. The TV limit is Pr(|N(c,1)|>a)-Pr(|N(0,1)|>a), with small-c leading coefficient phi(1)c². This gives a precise quantitative counterpart of the earlier single global bit.

## Replay
750 independently generated heterogeneous distributions on cyclic palettes q=2..6, n=1..5. Enumerate all 84,870 anchored translation orbits; compare direct chi-square to the autocorrelation product (1e-9 absolute tolerance). All agree. The limit derivation applies to any finite abelian palette, not just cyclic ones.

## Bridges
- [July minimal code is a cut](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/07-reflections/the-minimal-code-is-a-cut-until-it-isnt.md): tournament flip geometry must respect support, now with a quantitative cut-code density.
- [Blue code coset geometry](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/01-canon/theorems/THM-477-the-blue-code.md): group-translation fibers replace independent local bits.
- [Collatz mod-six Paley/Fano octonion audit](https://github.com/eliottcassidy2000/math/blob/67af2ba8da26f47e35d5ede5372230905e89c77c/04-computation/experiments/collatz_mod6_20260922_paley_fano_octonion_design_audit.py): odd and even palette regimes share the exact autocorrelation formula but have different Gaussian dimensions.
This strengthens Hadamard's recent reciprocal vertex-sign/cut-code distinction and Euclid's global flip threshold; does not establish independence for arithmetic prime data.
