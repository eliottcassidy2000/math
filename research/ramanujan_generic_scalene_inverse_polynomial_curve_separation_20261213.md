# Polynomial separation of inverse scalene curves for almost every fixed triangle

The [explicit algebraic triangle](https://github.com/eliottcassidy2000/math/commit/0cbe50b23a562d910793fa6e24f6ee90ced3c5e7) decodes exact atoms by Baker's linear independence theorem. Here we use a different mechanism: for Lebesgue-almost every **fixed** pair of side deficits, atom gaps and full precision-curve gaps admit polynomial bounds for all input sizes. This is not a bound for the particular square-root deficits, and does not require a bound on the total number of blocks if their number of distinct shapes is bounded.

Take d₁,d₂>0 with d₁+d₂<1; these give the three side lengths (1−d₁,1−d₂,d₁+d₂) and half-perimeter one. Work in natural units. An atom has coordinate
`
X = ln S + d₁ ln(j/u) + d₂ ln(j/v),
`
where S is kept area, j inner width, and u,v the marked ordered widths. Bounds are S,j≤B and uv≤S. Two tuples with identical rational triples (S,j/u,j/v) are considered the same atom before choosing a placement. The atom probability is the total shape area in that class divided by S, hence rational with denominator at most B.

**Atom separation.** For almost every fixed placement, for every ε>0 there is c>0 so that distinct candidate rational triples have
`
|ΔX| ≥ c B^(−7−ε)
`
at every B≥2. No prior input bound is used to choose the placement.

## Counting strips with small directional slopes

The difference of two reads is a constant plus d₁a+d₂b, with a=ln(ju′/(j′u)), b=ln(jv′/(j′v)). Set r=max(|a|,|b|). For r>0 the set of deficits in the unit square where |ΔX|<h has measure at most 2h/r, by slicing in the larger-slope direction. If r=0 but the rational triples are distinct, S≠S′ and the gap is at least 1/B regardless of placement.

There are O(B³ log(2B)) candidate tuples: for a given area S there are ∑_{u≤S}⌊S/u⌋≤S(1+ln S) choices of widths, then sum over S and multiply by the possible j. For pairs with r≥1/B, the strip bound and the square of this count give total bad area O(h B⁷ log²(2B)).

For the remaining pairs, fix the whole primed tuple and fix S and j. There are O(B⁵ log(2B)) choices of these fixed parameters. The interval |a|<1/B allows only O(1) possible u because the successive log u values for u≤B are separated by at least 1/B; similarly there are O(1) possible v. For a nonzero a or b the logarithm is a ratio of distinct positive integers at most B², so r≥1/B². This contributes at most O(h B⁷ log(2B)). The total bad area is therefore O(h B⁷ log²(2B)), with the fixed direction coordinates not required to change with B.

Set h=B^(−7−ε) on dyadic B, sum the resulting bad areas, and apply Borel–Cantelli. Excluding the countable union of exact collision lines handles the finitely many initial scales by a positive placement-dependent constant. The next dyadic scale handles every integer B. Taking a countable intersection over positive rational ε proves the assertion for every ε>0.

## From atom gaps to output precision, for at most K distinct blocks

Let both atom laws have at most K distinct atoms, and suppose the laws differ (common-scale collisions which leave the entire law invariant remain indistinguishable). Put h₀=1/(4K log(2B)). In the union of supports set z_i=exp(h₀X_i), with signed masses w_i. There are m≤2K distinct z_i, all in [1,2], and their separation γ is at least h₀ times the atom gap. Here X≥0 since u,v≤S and d₁+d₂<1, and X≤2 ln B. Some nonzero signed mass has absolute value at least B^−2.

For each i the Lagrange polynomial of degree m−1, equal to one at z_i and zero at the other nodes, has coefficient ℓ¹ norm at most (3/γ)^(m−1). Pair it against the signed law. Hence the fixed sampling grid s=h₀,2h₀,…,(2K−1)h₀ contains a partition-function difference at least B^−2(γ/3)^(2K−1); the zeroth moment of the signed law is zero. On this grid partition functions are at most e. The [KL conjugate formula](https://github.com/eliottcassidy2000/math/commit/9a3ac7f14087cc2066e037f4983a989d9899b2e4) in natural units is J=(1/s)ln∑p_i e^(sX_i), so a conjugate sample separates the curves by at least e^−1 times the partition gap. Taking the supremum in the conjugate is 1-Lipschitz with respect to sup-norm errors of the primal curve. In fact the inverse infimum is 1-Lipschitz as well. Therefore their full precision curves are separated in sup norm by at least
`
c_(placement,ε,K) · B^[−2−(7+ε)(2K−1)] · (ln(2B))^[−(2K−1)].
`
This gives a noiseless finite-candidate decoding margin, and a sufficient noise threshold under whole-curve sup norm or exact-grid conjugate access. It does not promise an efficient solver, or say that finitely many noisy point samples of the primal curve suffice. Quantitatively sharp exponents, and conditioning at the explicit fixed algebraic triangle, remain separate.

The [older Collatz mod-6 chart](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/collatz_mod6_20260917_cell_ordering_scale.md) uses a retained spatial address to separate chart locations; here an address is an ordered rational ratio pair, and accounting for the small-slope addresses is essential before transferring the bound through the inverse. The actual decoder is a finite moment argument, not an arithmetic Collatz implication. [Baker's primary theorem](https://www.cambridge.org/core/journals/mathematika/article/linear-forms-in-the-logarithms-of-algebraic-numbers-ii/123780AC339E1DAD5460D936F2C863CE) justifies the separate *explicit* exact inverse, not the almost-everywhere metric proof used here.
