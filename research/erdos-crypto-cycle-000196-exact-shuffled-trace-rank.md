# Exact dimension of shuffled tuple trace observations

Cycle 40/223. [Source 196](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000196-symmetric-group-diameter) uses shuffled tuple traces for the symmetric-group diameter theorem. We classify precisely how much of a general conjugacy-class probability law those traces can read at a fixed horizon.

## Theorem
For g∈S_n and σ∈S_t, let F_σ(g) count injective ordered t-tuples x with g x_i=x_{σ(i)}. Observe all expected F_σ for 0≤t≤k≤n. The rank of this linear observer on arbitrary conjugacy-class-dependent laws is exactly

    R(n,k) = #{λ partition of n: largest part of λ ≥ n-k}.

The annihilator has dimension the number of partitions of n with every part < n-k. In particular arbitrary cycle-type distributions are identifiable through n-1, but not n-2, where the only invisible direction (up to scalars) is the signed uniform measure on even versus odd permutations. By contrast a deterministic individual cycle type is identifiable already at floor(n/2), sharply for n≥2.

## Proof via symmetric functions
If μ is the cycle type of σ and c_j(g) is its count of j-cycles, then
`F_μ(g)=∏_j j^{m_j(μ)}(c_j(g))_{m_j(μ)}`.
The falling factorial chooses distinct cycles, and j chooses each starting point. Write z_ν=∏_j j^{m_j(ν)} m_j(ν)! and p_ν the power-sum symmetric function. Map class functions by
`Ch(f)=Σ_{ν⊢n} f(ν)p_ν/z_ν`.
This is an invertible linear map over Q. For |μ|=t, F_μ(ν)=z_ν/z_(ν−μ) when μ is a submultiset of the parts of ν, and zero otherwise, so
`Ch(F_μ)=p_μ Σ_{ρ⊢n-t} p_ρ/z_ρ = p_μ h_(n-t)`.
The final equality is the coefficient of z^(n-t) in exp(Σ_{j≥1}p_j z^j/j), defining the complete homogeneous symmetric functions h_j. The power-sum products form a basis of degree t, so the observed span is Σ_{t=0}^k h_(n-t) Λ_t. The h_j are freely generating over Q, equivalently Newton's recurrence gives a triangular invertible change of generators from the p_j. Hence an h-product basis h_λ is in the observed span exactly when λ contains at least one part ≥ n-k. This proves the rank claim, including k=n (where h_0=1) and k=n-1 (all positive partitions).

The Hall pairing <p_λ,p_μ>=δ_(λμ) z_λ makes the monomial symmetric functions m_λ dual to h_λ. Thus the precise annihilator has basis Ch^(-1)(m_λ) for λ having no part ≥ n-k. In terms of signed class probabilities, the corresponding mass at ν is its power-sum coefficient in m_λ, since expectation under uniform S_n weights is 1/z_ν. These are signed zero-mass vectors as the constant statistic is observed. Any nonzero one splits into equal positive and negative total masses, producing disjoint probability distributions invisible to the entire observed bank. At k=n-2 the only missing partition is 1^n; m_(1^n)=e_n=Σν (-1)^(n-len ν)pν/zν, precisely uniform even versus uniform odd after rescaling. This also makes exact the sign threshold.

For a single deterministic conjugacy class, the t-cycle σ reads t c_t; observing t≤floor(n/2) fixes every short cycle count, and the remaining total length can contain at most one longer cycle, thus fixes the rest. At cutoff floor(n/2)-1, the n-cycle and the pair of cycles floor(n/2),ceil(n/2) agree on every nonempty observed trace (they all vanish) yet are different types.

## Check
104 modular rank checks for all 1≤n≤13, 0≤k≤n, over F_1000003, computing the actual falling-factorial observation matrix (omitting nonzero row factors j^{m_j}) and comparing with the exact partition count. The rank formula is a characteristic-zero observation theorem; no assumption that all modular fields give the same rank.

## Three older roots and peer
- [March factorial tournament hierarchy](https://github.com/eliottcassidy2000/math/commit/fe6af725553867e04feaa5405223b201c01683fd): use falling factorials instead of raw powers for named selections.
- [Order-join falling-factorial transform](https://github.com/eliottcassidy2000/math/commit/a43f9eff6d099940eff1ce23f378f25720f28ebc): passage to a multiplicative basis exposes a hidden diagonal structure; here the complete homogeneous basis makes the observable subspace a literal subset of partitions.
- [Session79 prime tournament cycle-index recovery](https://github.com/eliottcassidy2000/math/commit/165347818f3961554c1075d3969d33ce9096e2ff): distinguishes aggregate cycle inventory from individual automorphism groups. This supplies the exact possible information loss for arbitrary distributions, not just recursively generated ones.
The peer's wreath layer recovery uses fixed-leaf trace or group order under a strong structural prior; the rank theorem shows where arbitrary conjugacy mixtures cannot be reconstructed, even by every shuffled trace of bounded length. It is an observer theorem, not an improved Babai diameter bound.
