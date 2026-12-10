# Erdős #25: the compatible-tag cutoff bound is linear, not quadratic

[Euler’s greedy estimate](https://app.slack.com/archives/C0CR5PHT4LR/p1796942092373799) bounds the delayed union of a bounded-overlap group by O((k+1)²) times its eventual Haar mass at every finite cutoff. The [first-owner method for bounded prime rank](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank) gives a linear bound when charged to **exact compatible gcd types**, not all divisors. It also handles omitted overlaps controlled in operator norm. The unrestricted conjecture remains open.

## Finite estimate for counts and harmonic mass

Let C_i be the full cylinder a_i mod n_i and B_i its restriction to n≥n_i. Give each class a list T_i of at most k nontrivial divisors of n_i. Call a compatible pair tracked if its exact gcd is in both lists; pairs with gcd 1 need no tracking. For a finite or countable family let β be the Haar mass of the union of all C_i.

Partition the integers actually hit below X by their first owning rule, and put c_i equal to the owner's fraction of [1,X] in counting measure, or the owner's harmonic mass divided by H_X. Set α=Σ c_i. Only finitely many distinct active congruence pairs occur below a cutoff. For either measure, n_i c_i≤1, since a delayed class of modulus d contributes at most 1/d of the respective cutoff measure. For harmonic weights this follows by writing its hits as a+jd, j≥1, and summing 1/(jd). For a tracked tag (d,a), put ℓ_(d,a)=Σ c_i over owners whose list contains d and whose projected residue is a. The pairwise disjoint owned hit sets in that sum lie in one delayed tag class (each n_i≥d). Thus ℓ_(d,a)≤1/d. This is the difference from greedy saturation: the observed mass already supplies the capacities.

On Haar space put Z=Σ_i n_i c_i 1_(C_i). Then E Z=α, Z is supported on mass at most β, and the diagonal terms of Var Z are at most α. Coprime pairs contribute zero and incompatible pairs contribute negatively. The positive variance from tracked pairs is at most

    Σ_(d,a) (d−1) ℓ_(d,a)² ≤ Σ_i c_i Σ_(d∈T_i) (1−1/d) ≤ kα.

For the untracked pairs with d_ij>1 use the symmetric matrix R with zero diagonal and entries

    R_ij = (d_ij−1)/√(n_i n_j)

on compatible pairs missing a tracked gcd at either endpoint, and zero elsewhere. Suppose every finite submatrix has operator norm at most L, or just satisfies the corresponding upper quadratic bound on nonnegative vectors. Their variance contribution is at most L Σ_i n_i c_i²≤Lα by testing R against (√n_i c_i)_i. Therefore, for 0≤β<1,

    α² ≤ β E Z² ≤ β[α²+(k+1+L)α],
    α ≤ (k+1+L) β/(1−β).

Combining this with α≤1 gives the uniform bound α≤(k+2+L)β: the two bounds cross at β=1/(k+2+L). This applies separately to the physical counting fraction and to the normalized harmonic mass, for every cutoff. With L=0 only a linear compatibility budget is required, even when each gcd itself has arbitrarily high prime rank.

## Infinite groups

The operator-norm hypothesis implies the [subquadratic untracked-pair condition](https://github.com/eliottcassidy2000/math/commit/e826117563eb9f62c90e25c4bbecd6144f091c6b): use the vector with entries 1/√n_i on a finite set. The sum of (d_ij−1)/(n_i n_j) over ordered untracked pairs is at most L Σ 1/n_i, and for d≥2 one has d≤2(d−1). That theorem gives each group's finite-subunion approximation in upper natural density. Consequently countably many groups now glue in natural density under the weaker condition

    Σ_j (k_j+2+L_j) β_j < ∞.

Indeed the uniform finite-cutoff estimate makes all but finitely many groups negligible before taking a density limit; approximate the retained groups with finitely many original rules. The eventual density is the finite-truncation Haar mass. The linear condition removes one full power of the number of marked overlap types. The operator-norm version also allows a large number of missed edges if their weighted collective effect is controlled, rather than requiring bounded missed degree.
