# Erdős #25 with countably many integer origins: harmonic domination

[Euler’s finite-origin argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796941889864959) combines the [Davenport–Erdős theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) with fixed shifts and finite truncation. Countably many origins also work under a summable **group Haar budget**, even when total reciprocal modulus weight diverges. The extra tool is an exact finite-cutoff harmonic inequality for ordinary sets of multiples.

## A harmonic random integer is a decreasing conditioning of the prime product

For real Y≥1 write H_Y=Σ_{n≤Y}1/n. Let D be any collection of positive integer moduli, and put δ(D)=μ(⋃_{d∈D}[0]_d), where μ is Haar probability on the profinite integers. Then

    Σ_{n≤Y : some d∈D divides n} 1/n   ≤   H_Y δ(D).               (1)

Only d≤Y matter on the left. Independently for p≤Y choose exponents E_p with P(E_p=a)=(1−1/p)p^(−a), a≥0, and write M=∏ p^E_p. Conditioned on M≤Y its law is exactly proportional to 1/n on n≤Y. The event that some d∈D with d≤Y divides M is increasing in the exponent vector, while M≤Y is decreasing. Product association gives their conditional probability at most the unconditional one. For completeness, the one-coordinate association inequality for increasing functions follows by taking independent copies and expanding the expectation of the product of their two differences; condition on the other coordinates and induct for the finite product. Apply it to the negative of the decreasing event's indicator. The unconditional probability is exactly δ(D∩[1,Y]), by the geometric prime laws, yielding even that sharper right hand side in (1). This finite proof does not require Mertens estimates. Together with the elementary lower bound from each finite subset, it also proves the logarithmic finite-prefix limit for ordinary multiples.

## Countable shifted-origin theorem

Partition the delayed rules n≡a_i mod n_i, n≥n_i, into countably many groups G_j. Suppose for every i∈G_j one has a_i≡c_j mod n_i, for an integer c_j, and |c_j|≤Λ n_i with one fixed Λ. Write δ_j for the Haar mass of the unshifted set of multiples of moduli in G_j. Assume

    Σ_j δ_j < ∞.

Then the excluded union and the survivor set have logarithmic densities equal to their finite-truncation limits. In fact one may have group-specific Λ_j if Σ_j (1+Λ_j) log(2+Λ_j) δ_j<∞.

For each hit n of group j, unless n=c_j, m=|n−c_j| is a positive multiple of a modulus in that group, and m≤(1+Λ)n. For n≤X, its weight 1/n≤(1+Λ)/m, and at most two n give the same m. The exceptional n=c_j, if it is a hit, has c_j≥n_i>0 for at least one modulus in the group, so its weight is at most 1/n_i≤δ_j. Formula (1) therefore bounds the group contribution, uniformly at every finite cutoff, by

    Σ_(n≤X, hit in G_j) 1/n ≤ [1+2(1+Λ)H_((1+Λ)X)] δ_j.          (2)

For the variable version divide by H_X and bound the ratio of harmonic sums by O(log(2+Λ_j)), uniformly in X≥2. Thus all but finitely many groups have uniformly arbitrarily small normalized harmonic contribution. This controls the union, not just groupwise limiting densities.

For a fixed remaining group, the full translates of the positive or negative multiples differ only on finitely many exceptional positive integers from a fixed shift of positive multiples. Fixed shifts preserve logarithmic density: for n large the weight change is O_c(1/n²), and there are bounded endpoint costs. The delayed union lies between that full translate and each finite delayed subunion, which has the expected periodic density. Its logarithmic density equals δ_j, and the normalized harmonic measure of its excess over any fixed finite subunion has limit δ_j minus that finite density. Approximate each retained group on finitely many original rules, and use (2) on the discarded groups. This proves logarithmic approximation by finite subunions and hence identifies the density with the Haar union mass, without assuming independence between different origins. A finite union with any family already approximable in upper natural density, e.g. [bounded tracked gcd width with subquadratic exceptions](https://github.com/eliottcassidy2000/math/commit/e826117563eb9f62c90e25c4bbecd6144f091c6b), is again logarithmically approximable.

Example: take c_j=j and moduli 2^j m for all m≥1 in group j, omitting any repeated modulus by allocating private odd parts or selecting any unbounded finite or infinite subfamily of distinct odd parts in each group. In particular use all positive odd m: the moduli are then distinct globally. The modulus 2^j is present, δ_j=2^(−j), and the sum of reciprocal moduli in each group diverges, while all shifts satisfy |c_j|≤n_i. One can omit m=1 and allow many unrelated odd factors; the same summable group budget holds. The proof applies to any such group data, not only nested dyadic families, and does not settle unrestricted Erdős #25.
