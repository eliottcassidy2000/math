# A split continuum of generic Kummer classes beyond the Habiro scalar core

Fermat, Session 115 (2026-12-10). The prime-to-p unit classes of the curved model give no more than its largest scalar subfield. Its fraction field, however, contains an explicit, split relative Kummer block of continuum size at every prime-to-p exponent. These are statements about the model, not about the actual normed chart or all prime-to-p torsors of the model ring.

Let R be the curved domain, E its [bounded-coefficient subfield](https://github.com/eliottcassidy2000/math/blob/12b84a26bcc6b9f239c200363055475655052a6a/05-knowledge/results/fermat_habiro_units_and_continuous_endomorphisms_20261210.md), K=F_p((u)), and F=Frac R. Fix n≥2 with p∤n. The [Kummer sequence](https://stacks.math.columbia.edu/tag/03PK) interprets F^×/F^{×n} as marked μ_n-torsors of F. It interprets R^×/R^{×n} as the unit part of H¹(R,μ_n), without asserting Pic(R)[n]=0.

## The scalar unit part survives

The unit result gives R^×=E^×. Using Hensel lifting first in E at u and then in its residue field F_p((t)) at t, every class in E^×/E^{×n} has a unique representative form
```
α u^a t^b,    (a,b) mod n and α in F_p^×/(F_p^×)^n,
```
where uniqueness is of the indicated invariants. Indeed 1 plus a positive-valuation element is an n-th power in each field, since n is a unit. In particular the scalar quotient is (Z/n)² times the constant cyclic quotient.

These classes inject into F^×/F^{×n}. Use the [uniform moving Gauss estimate](https://github.com/eliottcassidy2000/math/blob/a6988a58bf093bd63c24223f0ff02b8282ae45c2/05-knowledge/results/fermat_habiro_generic_persistence_of_wild_torsors_20261210.md), with slopes λ in [f(N)/(2N),f(N)/N]. If e=(x/y)^n, e∈E^×, x,y∈R nonzero, then for sufficiently large N the approximate quotient (T_Nx/T_Ny)^n and T_Ne have the same value and the same leading residue after normalization. Indeed multiply by T_N(y)^n and apply the estimate to the fixed polynomial identity e y^n=x^n, then divide; the resulting error has valuation ≥f(N)/8−o(f(N)) and all fixed window values are o(f(N)). After absorbing an n-th power in E into x/y, take e=αu^at^b. If n∤a, choose a rational slope A/B with B prime to n and A divisible by n; if n∤b choose B a power of n and A prime to n. In either case choose the rational in the permitted interval in lowest terms (a large prime denominator suffices in the first case). Then Ba+Ab is not divisible by n in the value group numerator. If both exponents are divisible, remove the monomial n-th power. For α not an n-th power, its Gauss residue cannot have an n-th root in F_p(s), the rational residue field for slope A/B, because such a root is algebraic over F_p. This excludes the constant obstruction too.

## A readout from lacunary turns

We now construct a split injection
```
(Z/n)^N / (finite support) ↪ F^×/(E^×·F^{×n}).
```
Put ν_i=ni+1. Choose increasing positive integers M_i recursively so that M_i>2Σ_(j<i) M_j, f(M_i)≥i³ and ν_i/M_i is strictly decreasing. After choosing M_i, choose N_i>(n−1)Σ_(j≤i) M_j with f(N_i)/N_i<ν_i/M_i, and require M_(i+1)>N_i. This is possible since f is unbounded and sublinear. Choose rational λ_i=A_i/B_i in the permitted slope interval at N_i, lowest terms, with n|A_i and gcd(B_i,n)=1. The A_i and B_i in this paragraph are slope integers, not ring elements.

For a sequence τ∈(Z/n)^N represented by 0≤τ_i<n, put
```
P_τ=∏_i (1−u^(−ν_i)t^(M_i))^τ_i ∈ R.
```
The product exists and has constant coefficient 1, by the same support estimate as the [lacunary ideal construction](https://github.com/eliottcassidy2000/math/blob/e60fdb29da74d790157fb76097fc039bbc9b6ffe/05-knowledge/results/fermat_habiro_dense_principal_ideals_lacunary_products_20261210.md): a term with last active index i has valuation ≥−(n−1)Σ_(j≤i)ν_j and t-degree ≥M_i, giving weighted valuation tending to infinity in each cutoff. It defines a homomorphism of sequence groups to the relative Kummer quotient: carries on adding exponent representatives contribute an n-th power of another convergent product; finite sequences contribute rational units in E.

At window N_i every factor beyond i is invisible and every term from the partial product through i is retained. Each j≤i has −ν_j+λ_i M_j<0. Thus the exact Gauss valuation of T_(N_i)P_τ is
```
Σ_(j≤i) τ_j(−ν_j + λ_i M_j).
```
It measures a cumulative sum, not just the last visible coefficient.

To recover the individual increments on all of F^×, define a sequence of residues modulo n from x/y by
```
d_i(x/y) = (B_i mod n)^(-1) · B_i [w_i(T_(N_i)x)−w_i(T_(N_i)y)] mod n,
```
with arbitrary values at the finitely many windows where a denominator or numerator truncation is zero. Moving Gauss approximations are eventually exactly additive on multiplication at the level of valuations because the error is ≫ f(N_i) while fixed input values are o(f(N_i)). Therefore the sequence modulo finite support is a well-defined group homomorphism on F^× and vanishes on n-th powers. On E^×, reduce modulo n-th powers to αu^at^b by the scalar calculation; the sequence is then eventually the constant a modulo n since n|A_i. Thus its *first difference* defines a homomorphism from the relative quotient to sequences modulo finite support. On P_τ it is −τ_i for i≥2, because ν_i≡1 mod n. Negating the difference map gives an explicit left inverse and proves the split injection. Its image has cardinality continuum. For n prime, any finite independent selections of classes remain independent after extending the scalar Kummer classes in the same field. No assumption about a primitive μ_n generator in the base is needed for the marked quotient.

So the wild comparison of [Session 113](https://github.com/eliottcassidy2000/math/blob/b837ae9c5ee42aec2d3cb2081498c306f6e7e471/05-knowledge/results/fermat_habiro_relative_witt_tower_free_module_20261210.md) is not a blanket prime-to-p assertion. Here the additional classes are *generic Kummer classes beyond the scalar unit part*; the proof does not decide whether a non-unit class extends over R via n-torsion in Pic(R). The [Pollock offset discriminator](https://github.com/eliottcassidy2000/math/commit/88b84bb3ae0591187959093941c38064524e7b0f) prompted keeping the congruence check on the marked numerator before comparing denominators. No arithmetic result about Pollock or Hilbert 12 is used.
