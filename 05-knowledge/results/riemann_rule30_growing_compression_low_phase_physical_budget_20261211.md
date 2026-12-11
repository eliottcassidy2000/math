# Growing compression: fair low phases require a physical budget larger than n^(3/2)Q

2026-12-11. The [fixed-tilt square-root transition](https://github.com/eliottcassidy2000/math/commit/45782922f6d3b576161ea545408e1626f6f14974/05-knowledge/results/riemann_rule30_compressed_renewal_low_phase_digit_threshold_20261211.md) can be pushed to a physical horizon that is a vanishing fraction of the ordinary renewal span. The correct free parameter is the actual horizon per low-clock size, not the full clock size.

Let P=QK. Start with n iid uniform gaps G_i in {1,…,P}, as in the [optimal renewal lift](https://github.com/eliottcassidy2000/math/commit/373483437de480d5a4132b4e7401935a44e3fb49). Let θ→∞, z=exp(−θ/P), and H=floor(n E_z G) for the tilted gap weights proportional to z^g. Assume Q→∞, n→∞ and B=K/θ→∞. Under the original law conditioned on ΣG_i≤H, let δ be the total variation distance of the entire phase tape modulo Q from independent uniform phases. Then, with λ_n=H/(n^(3/2)Q),

    λ_n→∞:       δ→0,
    λ_n→λ>0:     δ→2Φ(1/(2√12 λ))−1,
    λ_n→0:       δ→1.

Here H∼nP/θ, so one can keep a growing low-phase tape fair while saving a growing multiplicative factor of physical rows. For example with P=2^m, polynomial n, θ=2^(αm) and K≈2^(βm), 0<α<β<1, the horizon is of order n2^((1−α)m) and the lowest (1−β)m phase bits across all n samples are jointly fair up to o(1) total variation. A transfer from low phase bits to low *mask* bits still needs the usual triangular phase chart. This does not assert any full Hamilton law in this strongly compressed regime.

## Upper digits have an exponential, rather than truncated-exponential, limit

Write G=V+QW with 1≤V≤Q, 0≤W<K. Under the product tilt these independent digits have weights proportional to exp(−V/(QB)) and a^W, respectively, with a=e^(−1/B). The upper truncation is at K/B=θ→∞ in scaled units. Thus W/B converges in all fixed moments to a mean-one exponential, by the geometric tail and the Riemann sum. In particular σ_W∼B and E_z G∼QB; this proves λ_n∼B/√n.

The needed uniform upper-sum local CLT now works at scale B, not K. Indeed for |u|≤πB the characteristic function of W at u/B is

    [(1−a)/(1−a^K)] · [1−(a exp(iu/B))^K]/[1−a exp(iu/B)].

Its modulus is ≤C/(1+|u|), uniformly eventually. On compact u sets it converges to (1−iu)^−1, so it has a uniform spectral gap away from u=0 on those sets. The centered near-zero Fourier expansion is uniform by the bounded third moments of W/B. Fourier inversion as in the fixed-tilt argument therefore gives the Gaussian local limit on scale σ_W√n and a uniform lattice-point bound O(1/(B√n).

For an observed low tape v, set T(v)=floor((H−Σv_i)/Q) and let r(v) be that division's nonnegative remainder. Its original conditioned density relative to the product tilted low tape is proportional to

    z^r(v) Σ_(j≥0) a^j Pr_a(ΣW_i=T(v)−j).

Under the tilted low law T(v)−nμ_W=O_P(√n), while an a-geometric j has size O_P(B). Both are o_P(B√n); also z^r→1 uniformly, since r<Q and B→∞. The local limit and the global bound show that the displayed ratio, after multiplication by (1−a)σ_W√(2πn), tends to 1 in L¹. Thus the conditioned low tape is o(1) in TV from the product low tape with one-digit weights proportional to exp(−V/(QB)).

For X=V/Q the latter is a product tilt by 1/B and the uniform variance of X tends to 1/12. At B/√n→λ the product likelihood converges on the log scale to N(−τ²/2,τ²), τ=1/(√12λ), by the centered-sum CLT and the second-order log normalization. E[(1−likelihood)_+] gives the middle TV value. The large-ratio limit follows by the vanishing log likelihood; the small-ratio limit follows by separating the tilted and uniform sample means at their midpoint. Passing from the low increments to the low phase sequence is a bijection.

## A direct formulation for sorted uniform row samples

When H≤P, the upper constraint on any one gap is redundant after the sum cutoff. All accepted n-tuples correspond exactly, via partial sums, to uniform increasing n-subsets of the physical rows {1,…,H}. Thus in the strongly compressed range the same theorem gives the transition for low residues of sorted uniform row samples, with no end-window or random-clock argument. For prescribed H≤P with H/(nQ)→∞ and H/n=o(P), select z so E_zG=H/n. The tilted mean is continuous and strictly increasing in z, with endpoints 1 and (P+1)/2; hence the choice is available eventually. For these H the ratio E_zG/P→0 forces θ→∞, and the exact mean identity

    E_z G = 1/(1−z) − P z^P/(1−z^P)

implies B∼H/(nQ)→∞ (the mean diverges, so z→1, and θe^(−θ)→0). The theorem applies with that prescribed horizon and needs no power-of-two assumption.
