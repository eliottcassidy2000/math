# First-visit clock moments: the exact remaining cut-suffix tariff

Conditional on the estimates in the pinned [Plasma first-arrival chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p04_backward_tree/first_arrivals_uniform.tex), the peer [joint Gaussian, starting position and mark limit](https://github.com/eliottcassidy2000/each-problem/commit/e1f6e0c9a988d6d5d0c321b85fe51828334fa12d) can be sharpened to a precise separation between strict-prefix moments and the unknown suffix-clock tail. This does not assert full moment convergence.

Fix a positive target y with basin density d(y)>0, let X→∞, and sample uniformly from x≤X visiting y. Use θ=log₂3, γ=1−θ/2, σ=θ/2. In Plasma's disjoint cut partition, x either lies in the finite cycle through y or has a unique cut z in L_y. Write t=l+a_z for strict arrival time l at z plus first-visit time a_z from z to y. Let A_z(X)=#{x≤X arriving strictly at z}; in this partition these are exactly the corresponding sampled starts. Define V=log₂(X/z)≥0 on a nonempty cut. For every fixed p>0 the following conditions are equivalent:
1. The absolute p-th moment of the centered normalized first-visit time converges to the corresponding standard normal moment.
2. The exact nonnegative tariff
   (1/[X(log₂ X)^(p/2)]) Σ_(z∈L_y) A_z(X) a_z^p
   tends to zero.

In particular a sufficient condition is Σ_z a_z^p/z<∞. The chapter supplies Σ_z 1/z<∞ with a polynomial reciprocal-height tail, but does NOT supply this time-weighted sum. The missing comparison is suffix time against cut height, not strict-prefix variance.

## Strict-prefix moment bound, uniform in cut
For any p>0 and X≥z, write w=l−θh, with h the prefix odd count. The chapter's strict row D_l(h;z,dU) weights each start by 2^(−w). On the allowed support x=z(1−U/z)2^w and the bounded mark d=1−U/z lies in [D_*,1]. Hence
 (z/X) Σ_(x≤X, strict at z) |l−V/γ|^p
 ≤ Σ_(l,h: w≤V+C) 2^(w−V) D_l(h;z,[0,8]) |l−V/γ|^p,
 C=log₂(1/D_*).

The chapter's strict-band variation estimate supplies
 D_l=Σ_(a,i) E_a(i) p_(l−a)(h−i),
 Σ_i |E_a(i)|≪_M(a+1)^(−M)
uniformly in z, for every M, including the empty row. Put c=a−θi, so |c|≤a. We first record a uniform weighted renewal bound. For any real u, unit-width exponent strip w'∈[u,u+1] and p≥0,
 Σ_(m,j: m−θj∈[u,u+1]) p_m(j) |m−u/γ|^p
 ≪_p (1+|u|)^(p/2).
For u≫1 this follows from the chapter's Gaussian binomial bound: in m∈[u/(2γ),2u/γ] it is a discrete Gaussian with width O(√u); outside this range the exponential tail absorbs any fixed polynomial. For u<−1, m−θj near u requires m≥(|u|−1)/(θ−1), and |2j−m|≥c(m+|u|), so the sum is exponentially small times a polynomial. Bounded u follows from the same tail. At each m the strip permits O(1) counts.

Split w≤V+C into unit strips with lower edge V+C−d−1, d≥0. After translation by (a,i) the renewal strip parameter is u=V+C−d−1−c. The centered time difference is (m−u/γ)+(a+(C−d−1−c)/γ). Using |c|≤a and the preceding bound, each translated strip contributes
 O_p((1+V)^(p/2)+(1+d+a)^p).
Multiply by O(2^(−d)), sum d, then sum |E_a(i)| using any M>p+2. This proves the uniform bound
 (z/X) Σ_(x≤X, strict at z) |l−V/γ|^p ≪_p (1+V)^(p/2).
The dependence on z disappears; no rate of convergence for the all-first-visit signed recurrence is required.

## Mix the cut coordinates, retaining the tariff
Set L=log₂ X. The normalized strict-clock variable
 Q_X=(l−log₂(X/z)/γ)/(σ√L/γ^(3/2))
has bounded absolute p-th moment for every p, uniformly in X (use the preceding bound, divide by X and sum 1/z; then divide by basin size/X→d(y)). For each fixed z with positive strict-arrival density, the same marked binomial renewal proof as the peer's CLT applies directly to the strict array; its shifts have superpolynomial time tails. The normalization with √L is asymptotic to √V at fixed z. If the strict density is zero the fixed z contributes vanishing probability. The finite-cycle contribution may be assigned Q_X=0; its probability tends to zero. The reciprocal-height tail and uniform bound A_z(X)≪X/z allow truncating the cut bank at a fixed height, yielding Q_X⇒N(0,1). Its higher moment bounds imply uniform integrability of |Q_X|^p and convergence of all absolute moments.

The full normalized clock R_X=(t−log₂(X/y)/γ)/(σ√L/γ^(3/2)) satisfies exactly off the finite cycle
 R_X−Q_X=(a_z−log₂(z/y)/γ)/(σ√L/γ^(3/2)).
Under sampling, the p-th moment of log₂(z/y) is uniformly bounded, since A_z(X)≪X/z and Σ_z (1+log z)^p/z<∞ by the polynomial reciprocal-height tail. The finite-cycle contribution to any fixed normalized moment is O_y(L^(p/2)/X), so negligible. It follows that E|R_X−Q_X|^p→0 if and only if the stated suffix tariff tends to zero (for p<1 use subadditivity; otherwise use Minkowski). In either case the difference also tends to zero in probability unconditionally: fix a finite cut bank, each a_z is finite, then use the reciprocal-height tail. From Q_X⇒N(0,1), R_X⇒N(0,1) unconditionally under source assumptions.

If the tariff vanishes, moment convergence follows. Conversely, moment convergence of R_X together with its distributional convergence implies uniform integrability of |R_X|^p. Since |R_X−Q_X|^p≤C_p(|R_X|^p+|Q_X|^p), and R_X−Q_X→0 in probability, uniform integrability forces its p-th moment to vanish. This proves necessity and sufficiency.

## Interpretation
The marked prefix is analogous to the [squarefree signed transfer resolvent](https://github.com/eliottcassidy2000/math/commit/360b7d3c080b10cc18e7c6e68918255e94cdde5b): the exact decomposition retains a named remainder. The old [adaptive first-crossing packets](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/collatz_adaptive_descent_packets_20261202/README.md) likewise distinguish coefficient envelope and actual trajectory receipt; a height distribution alone cannot fill the clock tariff. A sharp maximizing intercept does not supply a suffix-time upper bound. The next decisive test is a time-weighted count of tilted-minimum sites in the actual backward tree, not another central-limit approximation.
