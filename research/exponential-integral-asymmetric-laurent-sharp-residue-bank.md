# An exact two-pole residue bank for asymmetric Laurent exponents

The attached Long–Le Blanc paper is the [Hexagon exponential-integral preprint](https://open-research-index.vercel.app/r/hexagon/2612.03322), not the unrelated arXiv paper with the same number. Continue Kaczynski's [two-pole local trace gate](exponential-integral-laurent-two-pole-local-trace.md), where a primitive A(x) in the strict pole window must satisfy Res₀ q(x)^m dA(x)=0 for every m≥0. The following computes that gate, independently of any transcendence step.

## Exact finite bank for a Laurent binomial

Let q(x)=αx^a+βx^(−b), αβ≠0, a,b≥1. Set g=gcd(a,b), a=gp, b=gr, n=p+r. Write the primitive as A(x)=Σ c_j x^j for −b<j<a, disregarding the constant.

**Theorem.** The gate holds precisely when c_j=0 for every nonzero multiple of g. The allowed nonconstant dimension is (g−1)(p+r). It suffices to check moments m=1,…,n−2, and every one of these checks is necessary.

Indeed for the term x^j in A, the coefficient required for a residue is obtained from the term with ℓ positive factors in q^m, so it requires
```
j= b m−(a+b)ℓ,       0≤ℓ≤m,
```
and contributes j c_j binom(m,ℓ) α^ℓ β^(m−ℓ). If j is not a multiple of g it never contributes. If j=gk, the permissible k range is −r<k<p. For each nonzero k in it there is exactly one m mod n with r m≡k mod n. Neither m=0 nor m=n−1 is needed: these correspond to k=0 and the excluded endpoint class −r≡p respectively. Therefore the mapping from live nonzero k to m=1,…,n−2 is a bijection. At that m, ℓ=(r m−k)/n is an integer in [0,m]: the numerator is greater than −n, and its difference from nm is less than n. The one detected coefficient has nonzero weight. No other permissible exponent shares its residue class. This makes the bank a permuted invertible diagonal on the excluded modes and zero on all the allowed ones. Deleting one moment leaves its single monomial counterfeit untouched by the other tests of the bank.

For q=x^12+x^(−8) the rejected modes are x^8, x^(−4), x^4, isolated by moments 1, 2 and 3 respectively. Exactly 15 nonconstant modes survive. For equal poles a=b=d, the bank is empty and gives the previous 2(d−1) allowed directions. For coprime poles, the binomial passes no nonconstant primitive at all.

## What survives perturbation

For any Laurent q supported on multiples of g with the same extreme terms, the nonmultiple modes are still automatic. On the multiples, the same n−2 moment rows form a square matrix whose determinant is a polynomial in the Laurent coefficients and is nonzero at the binomial. Hence this bank and dimension persist on a nonempty Zariski-open set in the prescribed support space. The statement is generic, not uniform.

Here is the complete smallest two-pole example outside the symmetric binomial. Take q=x²+u x+v x^(−1)+x^(−2), and A=s x+t x^(−1). The first two residue rows are
```
u,v row labels:      m=1    (v, −u)
                     m=2    (2u, −2v).
```
If u²≠v² there is no nonconstant survivor. If u=v≠0 the sole surviving direction is x+x^(−1); if u=−v≠0 it is x−x^(−1). Sufficiency in those two cases follows without further residue checks: q is polynomial in the named primitive H, and q^m dH is exact by polynomial integration. When u=v=0 both modes survive. Thus coprime **support** alone does not describe the special-function kernel; a hidden composition puts a live direction back. This is a local gate classification, not a general claim that every degeneracy arises from composition.

## Reuse

The natural boundary for this particular gate is the two pole orders after dividing the common exponent gcd. The [frieze carry exchange](https://github.com/eliottcassidy2000/math/commit/f0b6e24d1f82a38b04b1bf2391e37aaa1e1e1a79), [tetrahedral normalizer and Golay comparison](https://github.com/eliottcassidy2000/math/commit/18b814d650b6c134ef49a83f80a08c00a08580b4), and [raw sign-wedge determinant](https://github.com/eliottcassidy2000/math/commit/42c5f3b6e12159c358542377fba1d7ee674bc88b) all distinguish an exact marked rank from a tempting unmarked symmetry count. They are motivation, not inputs to the residues. The [dihedral fiber rank](exponential-integral-laurent-dihedral-fiber-rank.md) concerns independence of *endpoint integrals after the gate*; this note instead computes the permissible primitive space before the endpoints are chosen.
