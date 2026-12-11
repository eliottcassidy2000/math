# An explicit determinant-line calibration at the real Frey cusp

**Scope.** This continues the [Tate finite-precision obstruction](absolute_tate_all_prime_finite_blindness_20261210/README.md) and [metrized elliptic comparison](elliptic_integral_comparison_tate_isogeny_20261209.md). No absolute shtuka or height-conductor conjecture is proved. The new target is an explicit, one-sided calibration on the actual Néron differential, including the small correction that survives after accounting for the logarithmic cusp. It applies to all elliptic curves over Q with positive minimal discriminant.

## 1. Checkpoint and primary comparison

The Dec 11 check located the announcement, not a public definition or proof of its claimed absolute coefficient object, on the [author's page](https://alpo.ge/) and publication listings checked. [Scholze's Gestalten, Lecture IX](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85) constructs a base-flow picture and explicitly distinguishes it from realizing shtukas over Spec Z. [Rio, §9](https://people.mpim-bonn.mpg.de/scholze/Rio.pdf#page=21) separates base prime and coefficient prime and puts the actual Betti line over infinity. The following calculation fixes a normalization on that classical archimedean line, without asserting that it descends to the proposed flow.

## 2. Exact formula and uniform one-sided error

For a minimal model with Δ>0 set g=gcd(c4³,Δ), let ω be its Néron differential, and define

    ||ω||²=(i/2)∫ω∧bar(ω),     h_ω=−log||ω||.

This is the Faltings Hodge normalization with the metric specified, to avoid an additive convention ambiguity. The lattice is rectangular; take a basis Ω(1,iy) with y≥1, and write q=exp(−2πy), L=log(1/q), j=c4³/Δ. Then j≥1728 and h(j)=logΔ+log j−log g. Put E4(q)=1+240∑σ3(n)q^n and U=−∑log(1−q^n). The standard modular discriminant and period identities (see [NIST elliptic/modular definitions](https://dlmf.nist.gov/23.15) and [period integrals](https://dlmf.nist.gov/23.6.iv)) give

    Δ|Ω|¹² = (2π)¹² q∏(1−q^n)²⁴,
    jq = E4(q)³ exp(24U),
    ||ω||² = |Ω|² y.

Thus the exact invariant is

    h(j)+log g−12h_ω = 6log(2π log j) + R,
    R = 3log E4(q) − 6log(1 + (3log E4(q)+24U)/L).

In this entire rectangular sector,

    1/j < R < 4000/j.

Here is an elementary uniform proof. Since q≤exp(−2π)<1/500 and σ3(n)≤n⁴≤16^(n−1), we have E4−1≤240q/(1−16q)<248q and 24U≤24q/(1−q)²<25q. Write W=3log E4+24U<770q, x=√E4. Then jq=exp W<5, x−1>100q and x<1.25. Now

    x/(1+W/L) − 1 = [L(x−1)−W]/(L+W).

Use 3log E4=6log x≤6(x−1), L≥6.28, and 100(L−6)−25≥L/3. The numerator is >qL/3 and the denominator is <5L/4. The resulting positive difference δ>4q/15 also has 1+δ≤x<1.25. Hence R=6log(1+δ)>q≥1/j. The upper bound is R≤3log E4<744q<3720/j. The coefficient bounds require no unproved height estimate.

At a cusp the first correction is sharp: E4=1+240q+O(q²), W=744q+O(q²), so R=(720−4464/L)q+O(q²), and in particular jR→720. The q-series are convergent with effective tails. The second-order cusp term is not a free convention one can set to zero; it has a prescribed sign and scale.

## 3. The concrete Stepanov target after normalization

For a semistable curve g=1: at a bad prime c4 is a unit and at a good prime Δ is a unit. For the semistable Frey chart of our earlier checkpoint, the dyadic transform gives Δ=a²b²c²/2⁸ and global minimal c4=J=a²+ab+b², with 3M²/4≤J≤M² for M=max(|a|,|b|,|c|). Thus h(j)=3log J=6log M+O(1). The marked local Tate lengths assemble Δ exactly; the above identities supply the actual absolute Hodge norm at infinity. For example the real roots have span M and smallest adjacent gap m=min(|a|,|b|,|c|). In that Frey integral model an independent real-period route gives

    ||ω||² = (16/M) K(√(m/M)) K(√(1−m/M)),

including the factor of four coming from the squared norm under the dyadic differential change. This is checked against the modular formula in the replay.

A sufficient, and on this sector quantitatively equivalent, effective Stepanov target is: for every ε>0, prove ||ω|| ≥ C_ε·N_E^(−1/2−ε) in this same Néron frame, with C_ε>0 effective. Indeed 6log(2π log j)≤6log(2π h(j)) is absorptive into δ h(j)+O_δ(1), so a bound for h_ω with leading slope 1/2 gives the slope 6 bound for h(j) after rescaling ε. Conversely h(j) bounds 12h_ω from above up to a constant. At zero slack the cusp term cannot simply be suppressed: the triples with smallest leg 1 and even leg 2^t give log j→∞ and a diverging 6log log j correction. This reduces ambiguity about what a quantitative theorem must measure, but the required global norm inequality is still missing.

[Independent numerical period replay](https://github.com/eliottcassidy2000/math/blob/44104411ab68b46c2e49833afde1d42da9afa1d9/03-artifacts/scripts/hadamard_frey_hodge_cusp_calibration_replay_20261211.cjs): 702 Frey parameter pairs and five high-cusp checks. The error inequalities and equivalence above are proved analytically, not inferred from the numerical replay.
