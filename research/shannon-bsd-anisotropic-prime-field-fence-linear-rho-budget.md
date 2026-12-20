# Anisotropic simplex fence makes the BSD local surplus linear in ρ/n

This follows the [actual Chapter 15 auxiliary-section construction](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L61300-L61460) and the [simplex Smith budget](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md). Here we keep the actual jet threshold and interval depth separately rather than charging them equally.

Fix the source's n and ρ, set μ=n/20 (the exponent 0.05n in Lemma 15.7), and κ=0.98 (its kernel fraction). The manuscript's local interval uses q^(ceil(ρK)). The two local thresholds have different units and μ≫ρ. The rectangular congruence spends the same amount on both. We can tailor the coefficient lattice to the actual rectangle that must be avoided after taking powers.

## The exact anisotropic ideal lattice

Let D=q+1, J positive integer, A>0 real, h≥DJ. In the degree h homogeneous forms over Z impose

    F ∈ I(A,J) = ( q^ceil(A(1−j/J)) Φ_q^j : j=0,...,J ).

The unimodular Φ-adic monomial basis from the simplex note gives the exact quotient

    ⊕_(j=0..J−1) (Z/q^ceil(A(1−j/J)))^D.

This holds even when A/J is not integral. The named exponent readout is the ceiling of the sloped Ferrers wall, not a rectangular collection of equal marks. Its determinant exponent is

    D Σ_(j=0..J−1) ceil(A(1−j/J))
       = D(AJ/2 + A/2 + O(J)).

Each ideal generator has nonnegative exponents (a,j) with a/A+j/J≥1. Each term of F^u has a/A+j/J≥u. Thus for B,M>0, F^u∈(q^B,Φ_q^M) when B,M are integers and u≥B/A+M/J (with strict inequality for the terms outside the target rectangle). For the actual source choose reduction B=ceil(ρK) and M=μK integral on the working scale: terms surviving outside have a<ρK, j<μK, hence strict sum <ρK/A+μK/J.

## Optimal slope of the local fence

For fixed block length L and factor exponent u=LK/(2h), the sufficient condition is

    ρ/A + μ/J ≤ L/(2h).

In the large h regime the determinant cost is proportional to AJ. AM–GM on x=ρ/A, y=μ/J shows AJ≥16ρμ h²/L², with equality when x=y=L/(4h). Therefore the least-cost straight simplex fence has exact intercept ratio A/J=ρ/μ, not one. This is the optimization within the straight-fence class, not a universal lower bound for arbitrary nonlinear auxiliary conditions.

## Global coefficient height and block budget

Fix b≥2 (now independent of n/ρ), a finite prime set P, and h an arbitrarily large multiple of bΠq. Put

    J_q = h/(bq),       A_q = (ρ/μ) J_q,
    L_q = ceil(4 μ b q).

For q∈P, D J_q≤h. The above weighted inequality yields F^(L_q K/(2h)) ∈ (q^ceil(ρK), Φ_q^(μK)) at the working scale. Thus the same local kernel implication as in (15.12) holds with blocks of length L_q, provided the manuscript's section-transport and saturated-reduction hypotheses hold. This is a polynomial ideal calculation before using those hypotheses. It uses the same auxiliary shortening F(P(z))^(K/(2h)), so the drop-of-width and fixed point thickness accounting do not change.

As h grows for the fixed finite prime set, the CRT intersection index gives

    limsup_h (log ||F||_∞)/h
       ≤ ρ (S_1+S_2)/(2 μ b²),

where S_1=Σ_{q∈P} log(q)/q and S_2=Σ log(q)/q². This follows from the exact index, the coefficient box of dimension h+1, and J_q=h/(bq); the ceiling terms contribute o(h). In the source, normalization by 2h gives archimedean cost per step at most

    C_E + ρ (S_1+S_2)/(4 μ b²) + o(1).

Counting whole blocks separately at each q still gives a local slope gain at least κρ Σ log(q)/L_q per step in the large-width limit. For sufficiently large q, uniformly

    κρ Σ log(q)/L_q  = [κρ/(4 μ b)] (1+o_q(1)) S_1.

In particular, as the minimum selected prime tends to infinity, the net coefficient of S_1 is

    ρ/(4 μ) [κ/b − 1/b²].

Choose b=2. Since κ=0.98, the bracket is 0.24, so this coefficient tends to 0.06ρ/μ = 1.2ρ/n. Restricting to sufficiently large primes, and choosing h after the finite set, leaves a uniform positive margin, for instance ρ/(20 μ). The divergence of Σ log q/q then pays any fixed slope loss, exactly as in the source argument. Optimizing over real b>1 gives b=2/κ, only marginally better than 2 (rational b can be realized by taking divisible h). Here we only need the integer b=2.

The original proof uses b=ceil(4n/ρ), and its displayed lower bound 2.92/b² for the net coefficient is of order (ρ/n)². The anisotropic fence gives order ρ/n instead. This is a strengthening of the auxiliary-form cost calculation, *not* an independently checked proof of the manuscript's arithmetic slope, specialization, support or independence transfers.

## Archive dictionary

- [Simplex jet index](https://github.com/eliottcassidy2000/math/blob/bb02162352b758675b06f3401c620f87f5ca02d9/research/shannon-bsd-prime-field-simplex-jet-index-and-auxiliary-height.md): triangular filtration replaces the rectangle; changing slope further removes the unnecessary equal-axis tax.
- [Pell split integral cyclotomic defect](https://github.com/eliottcassidy2000/math/blob/a7066bdefaebf8a59e923658c583d97caaaa45f2/05-knowledge/results/sqrt2_splitting_recursion_integral_cyclotomic_defect_20261209.md): separate local defects instead of compressing both into one scalar prematurely.
- [Pollock grazing window](https://github.com/eliottcassidy2000/math/blob/ac2ffd6335c266d82cc047c9b797612531791f/05-knowledge/results/cauchy_pollock_grazing_window_count_20261211.md): field-test wall is a literal lattice staircase whose dimensions vary with tilt.
- [Pentagon spare-before-birth](https://github.com/eliottcassidy2000/math/blob/dde58a1e31fc83420687835b767890dcdb56f9ed/05-knowledge/results/ready_return_pentagon_20261103/AUDIT.md): the auxiliary form must pay its cost on all labelled overlaps before generic point extraction. The CRT coefficient bound is the actual global reserve in this elementary stage.

The precise result is the integral Smith formula, weighted power inclusion, and coefficient-height versus block-length tradeoff. No analytic assumption or proof of BSD is silently imported into the elementary calculation.
