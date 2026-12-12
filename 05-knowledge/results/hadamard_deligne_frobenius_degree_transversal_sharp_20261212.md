# Exact Frobenius recovery from marked extension degrees

This sharpens the last descent step in the [wild-kernel companion lemma](https://github.com/eliottcassidy2000/math/commit/1520a49dc53d71e589e2d5b755f934e42e5e716a). It is an exact theorem about what powers can recover; it does not supply the representations on the singular variety in general.

Let d_1,...,d_m be a nonempty list of positive integer extension degrees. Let τ be the least number of distinct primes whose union of divisibility tests meets every d_i. If some d_i=1 put τ=∞. For a nonzero multiset of r scalars, the observations are the multisets of d_i-th powers, **with no correspondence assumed between the different observations**.

**Theorem.** The reads determine every multiset of r nonzero complex (or algebraic, characteristic-zero) scalars exactly if and only if r<2^(τ−1), with τ=∞ meaning every rank. For τ≥2 the sharp counterexamples even have equal determinants. For τ=1, equality of determinants raises the minimum ambiguous rank from one to two.

## Sufficiency: erase prime coordinates only after separating torsion packets

Suppose two multisets disagree but their observations agree. Subtract them as signed integer multiplicities. Partition the remaining scalars by ratios that are roots of unity. A power map never merges different packets, so every packet still has zero pushforward for every d_i. Choose a nonzero packet. After dividing by a scalar, it is an integer array on μ_L for some L. Split μ_L into its prime-power coordinates.

For any set J of fewer than τ prime coordinates, some d_i is coprime to every prime in J by definition of τ. Raising to d_i is invertible on those coordinates, so zero pushforward implies the ordinary marginal on J is zero. We did not require d_i to erase any prime-power coordinate *completely*: it suffices to read a coarser marginal onto coordinates where it acts bijectively.

An integer array whose marginals on fewer than τ coordinates vanish and which is not zero has positive mass at least 2^(τ−1). For τ=1 its entries sum to zero and integrality proves it. For τ≥2 pick a coordinate with at least two nonzero slices (there are at least two distinct support positions). Each nonzero slice has all marginals on fewer than τ−1 coordinates zero: these are marginals in the original array keeping the sliced coordinate as well. By induction each slice has positive mass at least 2^(τ−2). This supplies the lower bound. The initial multiset contains at least that much uncancelled positive mass, proving uniqueness below the threshold.

## Sharpness: a physical parity cube

Take a minimum set of primes p_1,...,p_τ hitting all d_i. For each i choose a primitive p_i-th root ζ_i. Put the products of an even number of the ζ_i in one multiset and the products of an odd number in the other. These products are all distinct by CRT. Any d_j kills at least one ζ_i, so toggling its coordinate pairs the two lists exactly after raising to d_j. Each multiset has 2^(τ−1) entries. If τ≥2, every ζ_i occurs equally often in both determinant products. For τ=1 a single scalar is determined by its determinant, while (1,1) and (ζ_1,ζ_1^(-1)) have the same determinant and equal observed powers. Add common entries to extend ambiguities to larger ranks.

As a concrete example, fiber degrees 6,10,15 need at least two primes to hit them. These degrees have gcd 1, yet a rank-two ambiguity with identical determinant remains. By contrast three pairwise coprime degrees greater than one force τ≥3, certifying every rank up to three. This explains why a gcd test loses information even when the geometric Frobenius powers are taken exactly.

## Consequence for companions

Once existence as descended continuous representations is established, a closed point x supplies a read of degree d for each point of its modification fiber rational over a degree-d extension of k(x). The theorem compares full polynomials at x whenever the available degrees have τ>1+log₂ r, or when there is a rational point. This is an alternative to the large-consecutive-degree condition. It works over the same coefficient-field enlargement as the smooth system; comparing eigenvalues in a common algebraic closure is justified by any one read having algebraic eigenvalues.

[Related even-return obstruction for actual finite monodromy](https://github.com/eliottcassidy2000/math/commit/934832eda665649a445040a4689eddbab5324e38): that result imposes additional global realizability conditions; the parity cube here is sharp at the level of a single Frobenius polynomial, with no claim that every ambiguity comes from global sheaves. This is the same distinction as keeping several independent reading directions in a marked gluing problem rather than merely counting them.
