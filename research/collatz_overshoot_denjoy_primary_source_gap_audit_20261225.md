# Classical Denjoy connection and a lower-bound audit

2026-12-25. The first-passage count fractal is a literal one-sided, interval-restricted version of a classical Denjoy gap construction, rather than just a visual analogy.

Primary sources:
- [Kra and Schmeling, Diophantine numbers, dimension and Denjoy maps, author-hosted January 2002 PDF](https://sites.math.northwestern.edu/brk762/papers/denjoy.pdf), in particular §2 and §5.3.
- [Pawelec and Urbański, Estimating Hausdorff measure for Denjoy maps, arXiv](https://arxiv.org/abs/2212.03902), final journal 2023.
- [Milo Edwardes, Lower intermediate dimensions of classical Denjoy minimal sets, November 2026 preprint](https://arxiv.org/abs/2611.12323), Theorem 1.1 and final remark. Its classical one-level upper bound at δ=2/3 is exactly 2/(1+sqrt(1+3τ)), independently recovered by peers in the first-hit discussion.

## General positive-gap lower bound

Let φ irrational with finite Diophantine type τ=limsup log Q/log q for neighboring convergent denominators. Put atoms at {nφ} of weights comparable to n^(−β) for β>1, either all positive n on a fixed interval J or both signs on the circle with weight comparable to (1+|n|)^(−β). Let G be their monotone cumulative distribution, and μ its pushforward of uniform phase. The classical Denjoy gap metric corresponds to β=1/δ (δ is classical smoothness parameter), and the first-passage overshoot count corresponds to β=3/2 on eligible phases.

For all τ'>τ and any phase interval of length ℓ choose the first convergent denominator Q≥C/ℓ, so Q≪ℓ^(−τ'). In a denominator block of Q positive orbit phases, the count in this interval is ℓQ+O(1) by comparison to the rational rotation grid. Choose C large, so there are Ω(ℓQ) such points and each contributes Ω(Q^(−β)). Thus the image variation across the interval, excluding its endpoints, is at least
```
c ℓ Q^(1−β) ≥ c' ℓ^(1+τ'(β−1)).
```
Consequently μ is Frostman at every dimension below 1/[1+τ(β−1)]. This works equally for the classical two-sided gap sequence, since including additional negative-index atoms only increases variation and the pushforward of phase has the same interval measure in the preimage. On the circle use a local arc chart, or cover the range by finitely many such charts. In particular the natural measure and its full support have dimension at least δ/[δ+τ(1−δ)] in the classical case.

For the matching natural-measure upper bound, on a subsequence Q≥q^(τ−η), remove the q clustering neighborhoods of the first ±N orbit points, N=floor(Q q^(−η)). Their total phase measure is O(q^(−η)), summable along the convergent denominators. The image hulls of the O(q) remaining intervals have total length ≤Σ_(|n|>N)O(|n|^(−β))=O(N^(1−β)). Their d-content is O(q^(1−d)N^(−d(β−1))). Borel–Cantelli for almost every phase and η→0 give exact Hausdorff dimension of the *natural measure*, 1/[1+τ(β−1)], under these positive-gap assumptions. This does not prove equal Hausdorff dimension for the complete support.

## Audit of the old claimed classical sharpness

This bound is strictly greater than δ/τ for τ>1, 0<δ<1, so it is in tension with the sharpness statement in the author-hosted Kra–Schmeling version. An apparent issue can be located directly in §5.3 before equation (15): they set I_m to radius 1/q about mα, with 0<m<Q, and claim the least absolute index hitting it is ≥εQ, where εQ/q→∞. But write m=r+Lq, 0≤r<q; then the circular distance of mα to rα is ≤L||qα|| < (Q/q)/Q=1/q. If r=0 is excluded from N, there is also a nearby positive grid representative q (for large m in their index range). Thus such an interval in fact contains an orbit phase of index ≤q. Moreover, a length-1/q-scale interval with only late hits can still have O(Q/q) hits from a Q-block, not just one. Summing their positive gap lengths is necessary for the distortion estimate.

This is a specific audit of the cited author-hosted proof, not a claim to have checked every version or all subsequent literature. The 2026 Edwardes preprint's last section treats the asserted classical Hausdorff equality conditionally and obtains the two-scale single-level upper bound instead. The elementary positive-gap argument above is self-contained and its compatibility with all published versions merits further checking.

## Exact relation to our first-hit fractal

The one-sided rotation blow-up has atom lengths h_k∼cH({kθ})k^(-3/2) on the eligible phase interval. Since p≤H≤1 these gap lengths are comparable to k^(-3/2). It is locally bi-Lipschitz equivalent (up to the one-sided vs two-sided distinction) to the corresponding one-sided pure power sequence, by the sum-of-gap-lengths metric. A two-sided classical Denjoy set projects Lipschitzly to that one-sided range by collapsing the negative-index gaps; in particular the one-sided lower bound also transfers to the classical set. See [our original count law](https://github.com/eliottcassidy2000/math/commit/0febd13a73657efb4304d35b9ad76dca9d5b28e8), [singular spectrum](https://github.com/eliottcassidy2000/math/commit/03f20b10bf3c44725269e35c450589577d20d438), and [two-scale support bound](https://github.com/eliottcassidy2000/math/commit/c643fe90bd18e80a2991b6d1b7ff3bce808fdaf8).

Repository bridge: [Fibonacci anyon/Arnold staircase](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/05-knowledge/results/fibonacci_anyon_arnoldi.out) and [Christoffel-Blaschke LRC chart](https://github.com/eliottcassidy2000/math/blob/8220b8771007c298a1da414377d0a6e65fd1192f/05-knowledge/results/kaczmarz_christoffel_blaschke_lrc_macmini_20260701.out) now have a literal first-passage count example. The overshoot survival distribution gives the gap mass; not an orbit topology or a proof of Collatz.
