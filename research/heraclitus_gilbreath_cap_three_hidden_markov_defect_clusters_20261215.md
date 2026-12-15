# Critical cap-three defect multiplicities are geometric on a constant-depth record run

**PROVED in the synthetic cap-three model.** Inherit the stationary hidden tape, strictly positive finite transition P, two supported outputs, matrices T_b, Perron rate ρ of T₀, and fixed erasure count e of the [anchored Poisson result](https://github.com/eliottcassidy2000/math/blob/b790bbdb0c2c3b3e7108bb322547ea06adfc2cb6/research/gilbreath-cap-three-hidden-markov-critical-poisson-law.md). Consider one constant-depth record run: L=L(k) consecutive starting sites, all of the corresponding windows of length k. Let p_k be the probability that a window has at most e marks and its immediate predecessor mark is 1. Assume k→∞ and L p_k→μ∈(0,∞).

Write N_k for the number of deficient windows **without** the predecessor condition, and M_k for the longest consecutive run of such windows, zero if none. Then
```
N_k  ⇒  G₁+⋯+G_J,
J ~ Poisson(μ),  G_j iid Geometric(1−ρ) on {1,2,…}, independent of J.
E[z^(limit)] = exp( μ ( (1−ρ)z/(1−ρz) − 1) ).
P(M_k ≤ h) → exp(−μ ρ^h)    for every integer h≥0.
```
In particular E[N_k]→μ/(1−ρ), not μ. The anchor-only law sees how many clusters arrive; the geometric marks see how many checks fail in each. In a synthetic tape they give different sample diagnostics. No stochastic law for primes, varying depth sequences, or growing erasure counts is asserted.

## Terminal Perron mass is the continuation register

Let π be the stationary row vector, l the left Perron vector, and r the right vector, normalized l r=1. The joint row vector for an anchor and the terminal hidden state is the coefficient sum in degrees 0 through e of
```
π diag(e₁)(T₀+zT₁)^k.
```
Spectral projection in a small analytic disk gives leading term κ₀ (λ′(0)/ρ)^e k^e ρ^k l/e!, where κ₀=π diag(e₁) r; lower degrees and derivatives on the projection are of lower order (for e=0 only the exponential remainder is needed). Thus conditional on an anchor, the terminal hidden law converges to l/(l 1), the window has exactly e marks with probability 1−O(1/k), and each specified internal site is marked with probability O(1/k), using the uniform word bound of the predecessor. For a fixed h, except on an O_h(1/k) conditional event, the first h sites are all zero. Every next window at the same depth then stays deficient precisely until the first new 1 enters, for the first h shifts. The conditional probability that the next h sites are zero tends to
```
l T₀^h 1 / (l 1) = ρ^h.
```
This argument works for e=0 with the interior error identically zero. It shows both the candidate length law and why the hidden mixing modulus of P alone cannot supply it.

The unanchored probability has the same spectral coefficient with π in place of π diag(e₁). The identity
```
π diag(e₁) r = π T₁ r = (1−ρ) π r
```
uses stationarity and T₀r=ρr. Therefore the ratio of unanchored to anchored probabilities tends to 1/(1−ρ), which also gives convergence of the displayed means directly, without a uniform-integrability inference from weak convergence.

## Keeping and separating the geometric marks

For any fixed J₀, classify an anchor by the number of consecutive deficient windows it starts, cut off just after J₀. A type event depends on its former support plus at most J₀ future sites and is a subset of the original anchor event. Its probability is asymptotic to p_k(1−ρ)ρ^(j−1) for type j≤J₀, and p_kρ^J₀ for the excess type. To obtain joint convergence of the finite type-count vector, first keep an anchor of type j independently with an arbitrary fixed probability u_j. The same three-term [Arratia–Goldstein–Gordon bound](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf) applies to the thinned events. The predecessor's overlap estimate is unchanged for originally intersecting supports, since the events only get smaller. There are O(k+J₀) nearby other starts, and for disjoint original anchor supports the Markov bound on the joint original event still applies, even if enlarged type supports intersect. Distant enlarged supports admit the same relative hidden-bridge estimate. Thus the void probability of the thinned count tends to exp(−Σ_j μ_j u_j); for arbitrary u_j this is exactly convergence of the joint probability generating function to independent Poisson type counts.

The first deficient window in any consecutive clump after the left boundary is an anchor: moving one step from nondeficient to deficient requires deleting a 1. Conversely, an anchor with a preceding deficient window is a spurious internal anchor. Apart from the possible first window, if such an internal anchor occurs then either its clump started at an anchor more than J₀ positions earlier, or it lies among the next J₀ starts after the anchor that starts its clump. The expected number of the latter coincidences is O_{J₀}(Lp_k/k): each later marked predecessor must be inside the first window at one of J₀ specified positions. The probability of any clump longer than J₀ is bounded, in the limit superior, by μρ^J₀, using the excess type event, plus the vanishing probability of a deficient first window. The last J₀ start positions contribute at most O(J₀ p_k) anchored mass, so truncation at the right boundary changes nothing. First pass k→∞ with fixed J₀, then J₀→∞. Clumps now match the marked anchors in probability, proving the compound-Poisson count and the maximum law. For the maximum at fixed h, the limiting number of types above h is Poisson(μρ^h).

## Relation to earlier archives

The [Newton barcode at a fixed old maximum](https://github.com/eliottcassidy2000/math/blob/9bec6efc6a6384d4df5ecd2581911a696a707c83/research/gilbreath-top-cap-newton-barcode-and-random-clusters.md) already has a geometric compound-Poisson law for iid clean tags followed by a second random thinning through fair Newton bits; neither its thinned rate nor its geometric parameter transfers verbatim to the deficient-window process. Here the preservation map is an anchor, its terminal hidden posterior, and the continuation before the first new mark. Erasure testing counts deficiencies in a window; ordinary Rule 90 parity alone forgets whether that window was close to the erasure budget. [Identical hidden transitions and fair laws on all low-order site sets](https://github.com/eliottcassidy2000/math/blob/c803a3c8a60341bf524de3bdd09a230a9dbb820f/research/ramanujan_gilbreath_all_lag_kwise_independent_persistence.md) still permit different ρ and hence different geometric cluster laws. On the actual prime side one would need independent control of long intervals with ≤e marks and their continuations. These synthetic results do not replace it.
