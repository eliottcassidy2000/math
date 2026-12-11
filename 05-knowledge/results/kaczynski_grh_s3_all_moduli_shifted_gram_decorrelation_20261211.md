# Shifted Gram decorrelation for the discriminant −23 theta packets

2026-12-11 · overnight GRH checkpoint. This is proved for signed theta coefficients and all integer moduli, including even and ramified moduli. It is not a prime Type II estimate, nor a GRH proof.

Let a(n)=(r_(x²+xy+6y²)(n)−r_(2x²+xy+3y²)(n))/2, and let w be fixed and smooth with compact support in (0,∞). For residue sums S_c=Σ_(n≡c mod Q) a(n)w(n/X), define

    C_Q(h)=Σ_(c mod Q) S_c overline(S_(c+h)).

Let ε>0. For 2≤Q≤X and every h with gcd(h,Q)=g,

    |C_Q(h)| ≪_(ε,w) Q^(3/2+ε) √g.                         (1)

In the preceding all-moduli variance range X^(1/2+δ)≤Q≤X^(1−δ),

    C_Q(0) ∼ κ X ∫|w|²
    and     (1/Q)Σ_h |C_Q(h)|² ≪_(ε,w,δ) X Q^(1+ε).         (2)

In particular, for X^(1/2+δ)≤Q≤X^(2/3−δ), all unit shifts are uniformly o(X), with a power saving. In the wider variance range, all but O(X^ε Q/X times η^(-2)) *fraction* of the shifts have |C_Q(h)|≤ηX. The variance law alone gives neither uniform unit-shift decorrelation nor this density estimate.

## Proof

Use the all-moduli Poisson formula from [the preceding checkpoint](grh_s3_all_moduli_ramified_dual_lattice_variance_20261211.md). For an exact additive denominator d|Q and s a unit mod d, write

    T(s/d)=η(s,d) · [2X/(√N_d d)] Σ_(n≥1) A_d(n) e_d(−u_d s^(-1)n),
    A_d(n)=a(n) W(n/Y_d),  Y_d=N_d d²/(4X), |η|=1,

where N_d is 1 or 23, u_d is a unit, and W is Schwartz. There is no constant dual term; the two zero shells cancel. The coefficient bound |a(n)|≪ε n^ε follows from the norm-ideal interpretation of these two binary forms: each form counts, up to the fixed unit multiplicity, ideals of norm n in one ideal class of Q(√−23). For each split prime power p^v there are v+1 ways to index the exponents of the two prime ideals, and for inert or ramified prime powers no more. Hence |a(n)|≪τ(n). In particular Σ_n|A_d(n)|≪_ε Y_d(1+Y_d)^ε for all Y_d>0 (for Y_d<1 use rapid decay).

By additive Parseval, up to the sign choice of h,

    C_Q(h) = (1/Q) Σ_(d|Q) Σ_(s mod d)^* |T(s/d)|² e_d(h s).
    
Taking the product removes η exactly. Expand the two short shells. The inner frequency sum is the classical Kloosterman sum K_d(h,u_d(m−n)), even at the ramified prime. Its [Weil–Salié bound](https://link.springer.com/article/10.1007/s00208-023-02777-6), valid through prime powers and Chinese remaindering, is τ(d)√(d gcd(h,m−n,d)). Since the gcd is ≤g, each d contributes at most

    ≪ (1/Q)(X²/d²) τ(d) √(dg) · Y_d²(1+Y_d)^(2ε)
    ≪_ε (1/Q) √g d^(5/2+O(ε)).

Sum divisors, and shrink the input ε to prove (1). At d=1 interpret the Kloosterman sum as 1; rapid decay actually makes that contribution negligible to arbitrary power. The leading variance in (2) is the preceding checkpoint. The pointwise shell bound gives |T(s/d)|≪_ε d^(1+ε)≤Q^(1+ε). Parseval again now yields

    (1/Q)Σ_h |C_Q(h)|²
      = (1/Q²) Σ_(s mod Q) |T(s/Q)|⁴
      ≤ (sup_s |T(s/Q)|²/Q) · C_Q(0)
      ≪ X Q^(1+ε).

Chebyshev gives the claimed uniform fraction. This second argument uses no Kloosterman estimate.

## Consequences and where the prime difficulty stays

For a shift set H whose pairwise differences are all units, the normalized translated-row Gram has diagonal C_Q(0)/X and off-diagonal operator norm at most O(|H| Q^(3/2+ε)/X) by the row-sum bound. For prime Q, every set of distinct shifts qualifies. Separately, for H a uniform distinct m-subset of Z/Q, (2) implies expected squared Hilbert–Schmidt error off the diagonal ≪ m² Q^(1+ε)/X. Thus with probability tending to one the centered Gram tends to zero in operator norm whenever m²Q^(1+ε)=o(X), throughout the wider variance range. This is a concrete spectral window for the original signed automorphic coefficient rather than a model of independent phases. Neither argument isolates prime values of a(n). The exact single-signed-shell Poisson formula is what makes the Kloosterman argument work; after inserting primality or a fixed Vaughan Type II variable, the corresponding identity is still missing. A next test is to prove this shell identity after a marked divisor restriction, not merely to bound another model Gram.
