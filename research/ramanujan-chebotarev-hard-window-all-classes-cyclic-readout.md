# All Frobenius classes have the same hard-window scale after normalization

**Result.** Let E/K be fixed finite Galois, G its group, and C a nonempty conjugacy class with density d_C=|C|/|G|. For unramified prime ideals with Frobenius in C, uniformly in b≥a→∞,

    Σ_(a≤log Np≤b, Frob_p∈C) 1/Np = d_C log(b/a) + o_(E/K)(1/a).

The first endpoint of reciprocal mass one is exp(1/d_C)a+o_(E/K)(1) in log coordinate. For a fixed common ratio b/a>1, normalizing each class by its density makes all class masses agree to o(1/a). This is an unconditional proof using the boundary line, not a stronger prime-number theorem, a statement uniform in the field, or a Lean replay. The sign at any unshifted critical endpoint is not decided by this method.

## The class readout is one cyclic subgroup, not a nonabelian holomorphy assumption

Fix g∈C, H=⟨g⟩, M=E^H. Let δ_g mean the point indicator on H, not the indicator of C∩H. The induced class function at x∈G is

    Ind_H^G δ_g(x) = (1/|H|) Σ_(u∈G: u⁻¹xu∈H) δ_g(u⁻¹xu)
                   = (|C_G(g)|/|H|) 1_C(x).

Use the Fourier expansion of δ_g on H. If χ runs over its characters, then

    1_C = d_C Σ_χ conjugate(χ(g)) Ind_H^G χ.

The formula retains one marked element even when several different powers of g belong to C. For example for a 3-cycle in S₃, g and g⁻¹ are conjugate. Using the entire intersection instead of one mark without renormalizing would double the readout.

For Re s>1 take the Euler-log linear combination of L_K(s, Ind χ), with these same weights. By Artin induction of L-functions each factor equals L_M(s,χ) for the abelian extension E/M. After removing finitely many ramified terms, the coefficient at a first prime-ideal power is precisely 1_C(Frob_p). Higher powers contribute a holomorphic difference on Re s>1/2: their coefficients are bounded by a fixed group-dependent constant, and the prime-ideal sum of (Np)^(-2σ) converges for σ>1/2. The removed finite terms are holomorphic near the whole Re s=1 line. The logs are initially defined by their Euler series; the continuation here only needs local branches at each boundary point. See [Kedlaya's cyclic induction proof of Chebotarev](https://kskedlaya.org/ant/chap-artin.html) for the underlying class and L-function formalism.

For χ≠1, these factors are holomorphic there by the finite-order abelian Hecke theorem. The identity ∏_χ L_M(s,χ)=ζ_E(s) and the absence of zeros on Re s=1 for Dedekind zeta functions prove nonvanishing of each at 1+iτ, τ≠0. At s=1 the trivial factor ζ_M has a simple pole and so does ζ_E; the quotient has finite nonzero value, so each other factor is nonzero there as well. Thus only the trivial χ supplies the logarithmic singularity, with coefficient d_C. This uses no Artin holomorphy statement for a general irreducible representation of G.

## Hardening the readout

The Laplace transform of the positive reciprocal prime measure, minus that of d_C dt/t starting at 1, is therefore holomorphic at every imaginary boundary point. Apply the [two-edge band theorem](https://github.com/eliottcassidy2000/math/blob/cd438692364143bb3e60559def816ec821972478/research/ramanujan-split-prime-sharp-frequency-band-edge-cost.md) with an arbitrarily wide *fixed* band, taking a→∞ first. This yields the claimed hard error. In particular on the fixed-width log window [a,a+h] with h>0, the mass is d_C h/a+o(1/a); this is a local hard-window statement, not just a limit over proportional exponent ranges. At unit mass, perturbing the formal endpoint by ±ε changes the baseline by ±d_C ε/(exp(1/d_C)a)+O(a^−2). The o(1/a) error, then positivity, brackets the first exact threshold by arbitrary fixed ε.

The split-class special case agrees with the [full-boundary proof](https://github.com/eliottcassidy2000/math/blob/23e7d369519fae96adbabc9da4e92f167517cab0/research/erh-split-prime-hard-window-little-o-from-boundary-line.md); the [sharp germ constant](https://github.com/eliottcassidy2000/absolute-shtuka/blob/90bf4f14ffec0e56110eda7317aa142d3680f54c/research/fermat-split-prime-window-sharp-bandwidth-constant.md) is independent concurrent work. The rational unshifted endpoint can in fact have both signs by a [separate Mertens oscillation argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0bcca4ee41a5313dce00d5ffe189bffef19922cd/research/heraclitus-erh-critical-rational-window-oscillation.md). For non-split classes, complex conjugate weights in the cyclic Fourier readout are not a sign argument. This matters if trying to transfer the [split-only one-sided GRH test](https://github.com/eliottcassidy2000/absolute-shtuka/blob/7579f937e0ef704d845a1797c6ce12b7def50ca8/research/erh-split-prime-critical-window-one-sided-grh-perfect-squares.md): that test exploits the sign of a real zero contribution, which can change or vanish after class projection.

## Exact cancellation test at a shared zero: prime order and the A₅ contrast

For g of order m, fix a point s₀ with Re s₀>1/2, away from 1. Write r_j=ord_(s₀)L_M(s,χ_j) with χ_j(g)=ζ_m^j. These are nonnegative integers. By the same readout, the coefficient of log(s−s₀) for the class of g^k, with gcd(k,m)=1, is its density times

    P(ζ_m^(-k)), where P(X)=Σ_(j=0)^(m−1) r_j X^j.

All primitive-power classes therefore lose the zero **together**, exactly when Φ_m divides P in ℚ[X]. If one retains the zero, so does each of the others, even if their signatures differ. For m prime the cancellation criterion is especially rigid: every r_j must equal r_0. In comparison the sum of all p−1 density-normalized coefficients is p r_0−Σ_j r_j. Equality here only requires r_0 to be their mean. This is a loss from averaging, not from the analytic bandwidth.

For the two order-five classes of A₅ the normalizer inverts g, so automorphism of the intermediate field identifies the corresponding Hecke L-functions and forces r₁=r₄=A, r₂=r₃=B. Their common density is 1/5. The pooled zero coefficient is (2 r₀−A−B)/5; it vanishes at A+B=2 r₀. On that hyperplane the two individual coefficients are ±√5(A−B)/10. For instance the abstract multiplicity vector (1,2,0,0,2) has zero pooled coefficient and opposite nonzero class coefficients. These are exact integer multiplicity tests, **not** a claim that such a zero occurs. This sharpens the independently derived [cyclic transfer](https://github.com/eliottcassidy2000/absolute-shtuka/blob/0805420248dbc9d8f7f5dcd2747562b5fc4cec45/research/erh-frobenius-class-hard-window-cyclic-boundary-transfer.md) and [weighted multiplicity criterion](https://github.com/eliottcassidy2000/math/blob/bd0df79a94419a08df62921cd4c1b2be06e31086/research/erh-nonsplit-chebotarev-hard-window-cyclic-hecke-band.md). The archive analogy is the [marked hidden interaction card B02](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md): the difference channel survives even when the aggregate channel is zero.
