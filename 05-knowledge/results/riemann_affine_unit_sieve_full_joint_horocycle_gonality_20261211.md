# Additive unit filters preserve the full joint Haar law of composite gonality banks

The [finite conditional shear count](https://github.com/eliottcassidy2000/math/blob/b30872d6b07987d258370fbf86407b08b9c3c521/05-knowledge/results/riemann_composite_gonality_joint_unit_shear_local_cancellation_20261211.md) works below the common-pencil bound. The [composite one-slope Haar theorem](https://github.com/eliottcassidy2000/math/commit/aadb680f7fba7effc47cc6a1b8c6f64e29f8984e) handles primitive multiplicative samples. Here the full Haar limit, including multiple-pencil branches and unequal budgets, survives the additive requirement that **every shifted slope be a unit**. This uses an effective progression estimate and sparse inclusion–exclusion, not an assumption that neighboring slopes are independent.

For each p dividing n, remove any set R_p⊂Z/p of at most a fixed k residue classes, with |R_p|<p. In particular take R_p={−r mod p:r∈B} for a fixed admissible bank B of offsets including 0. Uniform s among the surviving residues gives, for some fixed η>0 and a Sobolev norm S,

    mean f(L(n,s)/√n) = Haar(f) + O_k(n^(−η) S(f))

for smooth compactly supported f on SL₂(Z)\SL₂(R). The same assertion holds uniformly after prescribing s≡b mod q₀, q₀|n and q₀≤n^γ for a sufficiently small fixed γ>0, as long as no prescribed residue conflicts with a forbidden class.

## A residue progression is a translated midpoint sample

Write u_x for the upper unipotent and a_y=diag(y,y^(−1)). The row lattice is represented by g_n(s)=u_(s/n)a_(1/√n). For s=b+d j, 0≤b<d, d|n and q=n/d, the identity is

    g_n(b+dj) = g_q(j) · u_(b/d) a_(1/√d).

Thus a full residue progression is exactly the all-residue midpoint sample of denominator q, tested after a right translation of polynomial size in d. The base-point shift is bounded uniformly in b.

Use [Einsiedler–Luethi–Shah, Corollary 1.2](https://arxiv.org/pdf/1901.03078) for primitive midpoint samples, together with the polynomial right-translation bound for their Sobolev norm (Proposition 3.6). To pass to all residues j mod q, split by g=gcd(j,q). The primitive sample at denominator q/g is right-translated by a_(1/√g) and has weight φ(q/g)/q. For g≤q^δ, choose δ small enough that the primitive power saving dominates the translation's polynomial Sobolev cost. The remaining weight is O(q^(−δ+o(1))) by the divisor bound and is handled by Sobolev embedding. Hence the all-residue progression has power-saving error

    O((n/d)^(−κ) d^C S(f))

for absolute κ>0, C, independent of b and d. This explicit two-step argument also accounts for the large-denominator exceptions in the sample, rather than treating all residues as primitive.

## Sieve without losing the power saving

The indicator of the survivor set is

    product_(p|n) [1 − Σ_(a∈R_p) 1_(s≡a mod p)].

CRT expands it into at most (k+1)^ω(n)=n^o(1) signed progression indicators of squarefree modulus d|n. In raw averages over all n residues, each term has mass 1/d. For d≤n^δ use the progression estimate above with δ sufficiently small; for d>n^δ the total mass of the discarded terms is at most n^(−δ+o(1)). The sum of the Haar main terms is exactly the survivor mass product_(p|n)(1−|R_p|/p). This product is n^(-o(1)) uniformly among admissible filters: the finitely many p≤2k cost a fixed constant, and for the others the logarithm of each local loss is O_k(1/p), with total o(log n). Dividing preserves a power saving.

If a class mod q₀ is prescribed, skip primes dividing q₀ (they are already checked) and apply the same expansion to the others; each surviving term has modulus q₀d and mass 1/(q₀d). For q₀≤n^γ, choose γ and δ small relative to κ and C. The large-d error still gains n^(-δ+o(1)) relative to 1/q₀, and the small-d progression estimate still saves a power. The additional conditioning therefore costs no new limiting bias.

## Consequence for joint gonality thresholds

Right shear by r sends the base lattice to the shifted one, exactly. For a fixed finite bank B, the joint law of normalized gonalities, conditional on all shifted slopes being units, is therefore the Haar law of the first ℓ¹ minima of those fixed shears of **one** common lattice. This extends beyond the single-line cutoff; in particular it transfers the [two-pencil determinant branches](https://github.com/eliottcassidy2000/math/blob/b6b867f5e652b7b0412da38967150432ac9f2dc4/05-knowledge/results/hadamard_shear_gonality_two_line_determinant_onsets_20261211.md) to arbitrary admissible composite moduli. The result also applies to arbitrary distinct fixed positive budgets.

For positive thresholds in a fixed compact range, one obtains a power CDF error by smoothing the event's complement, which is compact because sufficiently deep in the cusp every fixed shear has a short vector. A multiplicative radius band of width O(δ) has Haar probability O_B(δ) by counting primitive vectors in its planar annulus, and a small group convolution costs only a fixed negative Sobolev power of δ. Balance that cost against the smooth power saving. This argument makes no assertion in moving arithmetic last bins or when the offset bank itself grows with n.
