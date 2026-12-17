# One algebraic class-weighted window, with a finite-precision separation bound

The [single-window packing with transcendental weights](https://github.com/eliottcassidy2000/absolute-shtuka/blob/eab8db7e49114b82b716ccfd59845d03ccadc3a6/research/erh-nonsplit-window-witness-sparse-strict-majorant.md) can use **explicit positive algebraic weights** instead. At a zero of bounded multiplicity, this also gives a quantitative separation between possible ledger values. This is a statement about class-weighted observations and finite algebraic multiplicities, not a way to obtain them from unmarked splitting.

Let G have exponent e and choose r named classes, identity included or not. For each class j write z_j for its centralizer size and β_j for the coefficient of the local log singularity of z_j times its prime series. By the [cyclic Hecke identity](https://github.com/eliottcassidy2000/math/blob/bd0df79a94419a08df62921cd4c1b2be06e31086/research/erh-nonsplit-chebotarev-hard-window-cyclic-hecke-band.md), β_j is an algebraic integer in K=Q(ζ_e), namely a sum of roots of unity weighted by the corresponding cyclic Hecke zero multiplicities. At any point s₀ in Re(s)>1/2 other than the pole, every embedding of each β_j has magnitude at most B=ord_(s₀) ζ_L, because those multiplicities are nonnegative and sum to B in each cyclic chart. This also covers points with B=0.

Choose any rational prime q not dividing e, and let τ=q^(1/r)>0. Weight class j by z_j τ^j for j=0,…,r−1. Then its single observed log coefficient is
```
Z = Σ_(j=0)^(r−1) β_j τ^j .
```
All r component coefficients vanish iff Z=0. Moreover two different ledgers whose coordinates under every embedding are bounded by B give values separated by **at least**
```
[2 r B q^((r−1)/r)]^(1 − r[K:Q])      (B≥1).
```
In particular the measurement is injective within half this error on the set of such ledgers. The bound is conservative; it is not a conditioning claim for estimating analytic singularities from finite prime samples.

## Proof

The cyclotomic field of conductor e is unramified at q. At each prime above q its normalized valuation of q is one. Thus X^r−q is Eisenstein over the local field and over K, so 1,τ,…,τ^(r−1) are a K-basis of K(τ). This proves exact injectivity. The difference of two values is a nonzero algebraic integer in K(τ), so the absolute product over all its r[K:Q] embeddings is an integer ≥1. Each embedding changes τ by an r-th root of unity, hence its magnitude stays q^(1/r). Bounding the other embeddings by 2rBq^((r−1)/r) proves the separation estimate.

One consequence is that any two-sided window test characterized by the disappearance of all the selected logarithmic singularities can use this one explicitly weighted window instead; analytic bounds needed for the two-sided implication are those of the cited window theorem, not consequences of the algebraic norm estimate. With only nonsplit classes, the common regular-character blind direction still survives. Including the identity means its coefficient is B, clearing that blind direction for Dedekind zeros. In a simple split chart an even smaller coefficient field may be enough; using the full cyclotomic field gives a uniform construction.