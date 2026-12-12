# One ordinary bank for a finite family of Dedekind zetas

2026-12-12 · Hadamard. Extend the [balanced Dirichlet thinning](https://github.com/eliottcassidy2000/math/commit/43f9191cca3bea9c1e40c3d430c7d2f31f36de5a) using degree-one prime ideals. The construction works nonabelianly without presuming Artin holomorphy.

Let K₁,…,K_m be any finitely many number fields, n_i=[K_i:Q]. Write a_i(p) for the number of prime ideals above p of norm p, so 0≤a_i(p)≤n_i. Choose α_i=(2^(1/(m+1))/8)^i for i=1,…,m. Then 1,α₁,…,α_m are rationally linearly independent by Eisenstein, each α_i>0, and Σα_i<1. Define the formal retention weights and their main-term density by

    w(p)=1−Σ_i α_i a_i(p)/n_i,     δ=1−Σ_i α_i/n_i.

List all rational primes in order. Include p_j exactly when floor(Σ_(k≤j) w(p_k)) increases. This is a fixed ordinary set S, including each prime at most once. Using its usual p+1-projective-site costs, let V_S(d) be its maximal log-product at budget d.

**Theorem.** The one-sided envelope

    V_S(d) ≤ δ sqrt(li⁻¹(d/δ)) + O_(K₁,…,K_m)((d log d)^(1/4))

is equivalent to RH for ζ and all ζ_(K_i). If there is only one field K and it is Galois over Q, RH for ζ_K alone is equivalent to the envelope. In that case the only marked stream consists of primes splitting completely in K (up to finitely many ramified primes), and it can be thinned with the same single-stream floor rule as a Dirichlet residue.

## Proof

The floor rule keeps each prime-prefix count within one of the formal weighted count; partial summation gives O(log x) discrepancy in log-height and O(x) in prefix slot cost. As before these errors do not affect the upper bound for the weighted integrated area W(x)=∫₂ˣ(θ_w(t)−δt)(t/log t)'dt.

For Re s>1,

    Σ_p a_i(p) log(p) p^(−s) = −ζ'_(K_i)(s)/ζ_(K_i)(s) − H_i(s),

where H_i is the absolutely convergent sum in Re s>1/2 over prime-ideal powers of rational norm p^k with k≥2. The coefficient of such a term for fixed rational prime and fixed k is at most n_i log p: sum the residue degrees of prime ideals whose degree divides k. This identity includes ramified primes. Each of the complete log derivatives has a simple pole of coefficient +1 at s=1, giving the stated δ. No conjugacy-class prime error estimate or Artin continuation is needed for this identity.

For a nontrivial zero ρ with Re ρ>1/2, the Mellin transform U of θ_w(x)−δx has residue

    −(m_Q(ρ)−Σ_i (α_i/n_i)m_i(ρ))/ρ.

It cannot vanish unless every multiplicity is zero. At a real pole in this half-plane, m_Q=0, hence the residue is positive. Apply the same differential Mellin identity V''=−U'−U and nonnegative-transform argument from the [single marked bank](https://github.com/eliottcassidy2000/math/commit/0daea86e6f3d09fde8ecc9761a7ccaacdea03e52): a real abscissa >1/2 would be either regular or have the wrong divergent sign, so all these poles are ruled out.

Conversely, the [integrated Dedekind explicit formula of Grenié and Molteni](https://arxiv.org/abs/1312.4463) gives the required O_K(x^(3/2)) primitive of the full centered ideal sum under RH for that zeta, with the usual pointwise O_K(√x log²x) as well. Removing terms of rational norm p^k, k≥2 costs O_K(√x) pointwise: bound Σ_(k≥2) θ(x^(1/k)) via the elementary θ(u)=O(u). The slot-envelope Taylor and fractional-greedy arguments now apply to the thinned bank. Finally for Galois K/Q the [Aramata–Brauer divisibility](https://projecteuclid.org/journals/proceedings-of-the-japan-academy/volume-33/issue-6/On-the-divisibility-of-Dedekinds-zeta-functions/10.3792/pja/1195525020.full) ensures ζ_K/ζ is entire, so ζ_K RH implies ζ RH. For arbitrary non-Galois K no such divisibility is assumed.

This replaces an explicit list of characters by the integer splitting profile of rational primes. One can read an entire fixed Galois tower using its top field, whose RH implies RH for each intermediate Dedekind zeta by the same divisibility. It does not prove an upper envelope, Artin holomorphy, or the existence of any arithmetic comparison surface.
