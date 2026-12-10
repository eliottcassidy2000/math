# Erdős #25: uniform harmonic phase control and growing denominators

2026-12-10. **Status:** proved harmonic comparison for arbitrary unions of multiples on arithmetic phases, uniform even when the union varies with the cutoff. Application to a restricted class of [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), not the unrestricted problem or a Lean result.

## Phase comparison

Let M be any union of sets of multiples, finite or infinite, and let ν be normalized Haar measure on the profinite integers. For large Y, uniformly in M, in r mod D and in 1≤D≤(log log Y)^(1/3),

    (D/log Y) Σ_{n≤Y, n∈M, n≡r mod D} 1/n
       ≤ D ν(M ∩ {z≡r mod D}) + O(D^(3/2)/sqrt(log log Y)) + o(1).

The final little-o is uniform in the displayed range. The error is absolute, not relative to ν(M). In particular it vanishes for D=o((log log Y)^(1/3)).

### Nonprincipal harmonic characters: a fair-bit chain

Put s=1+1/log Y and choose N with probability n^(−s)/ζ(s). Its prime valuations V_p are independent geometric variables with P(V_p≥j)=p^(−sj). For a nonprincipal Dirichlet character χ mod D, pick a reduced residue class c with |1−χ(c)|≥1 (the nontrivial image contains a root of unity at distance at least 1 from 1). Set η=χ(c). For primes p≡c mod D in [exp((log log Y)^2), Y], expose the exact valuation when it exceeds 1. Conditional on V_p≤1 the bit has P(1)=p^(−s)/(1+p^(−s))≤1/2. Realize it by a flag of probability twice this, using a fair bit when flagged and 0 otherwise. Thus the number m of fair bits is a sum of independent indicators with mean Σ_p 2p^(−s)(1−p^(−s)).

By the [Siegel–Walfisz theorem](https://arxiv.org/abs/2004.02010) and partial summation, the reciprocal prime sum in that interval and class is ≫ (log log Y)/φ(D) uniformly for the displayed D. Indeed throughout the interval D≤log p, the exponential prime-counting error integrates to o(1), and the logarithmic log loss at the lower endpoint is only 2 log log log Y. Also p^(−s)≥e^(−1)/p there. Write L=log log Y; the mean of m is therefore ≫L/φ(D). Chebyshev gives E[(1+m)^(-1/2)]≪sqrt(φ(D)/L).

Condition on all flags and all other valuations. Up to a complex constant of modulus at most 1, χ(N) is η^j on fair-bit level j. Couple the uniform j-subsets as levels of a uniformly random maximal chain. Along each chain N increases by divisibility, membership in M is increasing, and N≤Y is decreasing. Consequently f_j = 1_{N∈M} 1_{N≤Y} N^(s−1) rises from zero, increases while nonzero, and drops once; it has supremum ≤e and variation ≤2e. The binomial probabilities b_j=2^(−m) binom(m,j) are unimodal with supremum O((1+m)^(-1/2)). Thus b_j f_j, extended by zero at the ends, has total variation O((1+m)^(-1/2)). Summation by parts against η^j gives the same bound for its character sum, since geometric partial sums are bounded by 2/|1−η|. Averaging over the chain and flags, and using ζ(s)≤1+log Y, proves uniformly in M:

    |Σ_{n≤Y,n∈M} χ(n)/n| ≪ log Y · sqrt(φ(D)/L).

### Principal term and general residues

For a unit phase, use character orthogonality. The principal term is the harmonic sum on (n,D)=1 divided by φ(D). Under the zeta law conditioned on those finitely many valuations being zero, membership in M is increasing in the remaining independent coordinates, and n≤Y is decreasing. Negative correlation and the geometric-exponent coupling with conditional Haar therefore bound that harmonic sum by w_unit times the total coprime harmonic sum, where w_unit = ν(M | (z,D)=1). Möbius inversion gives the latter as (φ(D)/D) log Y + O((1+log D)^2), uniformly here. Haar gives each unit residue the same membership probability w_unit: once unit, its remaining prime valuations have the same product law in every phase. This proves the displayed comparison for unit phases.

For a nonunit phase let g=gcd(r,D) and write n=g u. The remaining phase is the unit phase r/g mod D/g, and n∈M becomes a union of multiples for u (replace generator q by q/gcd(q,g)). Apply the previous result at Y/g. The scaling factor 1/g in the harmonic sum leaves the overall normalized error bounded by O((D/g)^(3/2)/sqrt(L)) + o(1). The conditional Haar factor is unchanged by this reparametrization. The modulus-1 cases use just the ordinary coefficient-one harmonic inequality. QED.

## Consequence for moving rational origins

In the [bounded-denominator moving-center theorem](erdos25_bounded_denominator_moving_centers_log_density_20261210.md), allow b_j=o((log log X_j)^(1/3)), not necessarily bounded. Keep gcd(b_j,m_i)=1 and b_j a_i≡a_j mod m_i for active m_i≤X_j, log(2+|a_j|)=o(log X_j), and log-dense cutoffs as in the [integer moving-origin note](erdos25_subpower_moving_centers_erdos_20261210.md). The proof translates to the multiples of the *active* moduli in t=b_j n−a_j and keeps the phase t≡−a_j mod b_j. Its conditional Haar mass is w_X exactly by CRT. Discard n≤2|a_j|+1 at o(log X_j) cost, and replace 1/n by b_j/t on the rest at O(1) total error. The uniform comparison gives upper logarithmic mass w_X+o(1) after the factor b_j. Finite old prefixes give the lower bound; positivity fills between the chosen cutoffs. No exchange with a nonuniform progression-asymptotic is needed.

## Connection and limit

The [recent six-orbit Paley packet discussion](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/wang_paley_ii_split_torus_four_regular_orbits_20261210.md) suggested isolating each nontrivial Fourier component instead of summing phase charges. Here the cancellation is from a random chain on equal-character prime coordinates, with only bounded variation of the marked event needed. It does not extend directly to arbitrary residue unions: along a divisibility chain their membership may oscillate without a variation bound. No Paley or permanent theorem is a proof dependency.

## Upgrade: simultaneous character values give a square-root denominator range

The equal-character chain above is not necessary. Uniformly for D≤sqrt(L), where L=log log Y, the phase bound improves to absolute error O(D/sqrt(L))+o(1). In the moving rational-origin consequence it is enough that b_j=o(sqrt(log log X_j)). The following argument replaces only the nonprincipal character estimate; the principal and nonunit reductions and all cutoff assumptions remain unchanged.

**Two-point flip estimate.** Let x=(x_1,…,x_m) be independent fair bits, z_i unit complex numbers with |1−z_i|≥1, and G(x)=∏_i z_i^(x_i). Write x^(i) for x with bit i flipped and

    Q(x)=Σ_i(1−z_i^(1−2x_i)),        Q₀=Σ_i(1−Re z_i)≥m/2.

We have G(x)Q(x)=Σ_i [G(x)−G(x^(i))]. The imaginary part Q−Q₀ is a sum of independent centered signed terms of size ≤1, so E|Q−Q₀|≤sqrt(m). Flip invariance of the fair measure gives

    Q₀ |E[fG]| ≤ Σ_i E|f(x)−f(x^(i))| + ||f||∞ sqrt(m).

For bounded real nondecreasing h, the first sum with f=h is 2 E[h(x) Σ_i(2x_i−1)] ≤ 2||h||∞ sqrt(m), because the signed derivative on each coordinate has one sign. Nonincreasing h is analogous. The product of two such bounded functions (not necessarily in the same monotone direction) has an O(sqrt(m)) sum by the product difference inequality. For the marked harmonic cutoff use the product `1_M(N) min(N^(s−1),e)` (increasing in valuation coordinates and bounded) and `1_{N≤Y}` (decreasing). Thus |E[fG]|≪(1+m)^(-1/2) with no requirement that the z_i coincide; m=0 is trivial.

**Apply to many residue classes at once.** For nonprincipal χ, choose all reduced residue classes c with |1−χ(c)|≥1, at least a fixed positive fraction of them since the cyclic image is uniform. Expose flags for primes in all these classes in the same interval as before. With D≤sqrt(L), Siegel–Walfisz still applies uniformly throughout the interval; summing its errors across at most sqrt(L) classes is negligible. Hence the fair-bit mean is now ≫L, independent of D. Averaging the flip estimate yields `|Σ_{n≤Y,n∈M}χ(n)/n| ≪ log Y/sqrt(L)` uniformly in χ and M. The normalized phase error becomes O(D/sqrt(L)); the principal remainder and reduction to unit phases are as before. This proves the upgrade. The argument is an absolute control on the harmonic distribution, not a relative bound on an arbitrarily small surviving Haar cell.
