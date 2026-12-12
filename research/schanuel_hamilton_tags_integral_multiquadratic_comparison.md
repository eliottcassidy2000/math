# Hamilton tags: exact polynomial separation versus integral gluing

This is a concrete bridge from the [December 12 Schanuel manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Schanuels-conjecture-December-11-2026/paper.pdf) and the [marked Hamilton factorization](https://github.com/eliottcassidy2000/math/blob/d5dda3218a1d94bcacfc724ae7395523b4f6123d/research/schanuel_hamilton_path_marked_singleton_factorization.md) to an integral comparison test. The prime-log implication below is conditional on classical complex Schanuel; the Kummer construction and every integer precision formula are unconditional. The model does not provide an absolute shtuka or prove Chan–Pak.

## Give the Hamilton support a faithful read

Let E be a collection of named directed arc slots, large enough to contain all arcs under comparison. For a tournament T write
```
P_T(X) = sum over directed Hamilton paths P in T of product_(e in P) X_e.
```
Its monomials are squarefree; a directed path is determined by its directed arc set. The unweighted Hamilton count is P_T(1,…,1). Distinct prime logarithms are Q-linearly independent by factorization. Schanuel would make them algebraically independent, so a polynomial identity at the log marks (in any degree, over algebraic coefficients) forces a formal identity. This tests path supports or factorization, not the realization of a missing integer count, and does not give finite observation precision by itself.

For the squarefree support there is also an unconditional algebraic surrogate. Fix an odd prime ℓ, distinct primes q_e≡1 mod ℓ, and odd positive integers m_e. Set a_e=ℓ^(m_e) q_e, α_e=√a_e, K=Q(α_e:e∈E), and keep the named order
```
R = Z[α_e:e∈E],  α_S=product_(e∈S) α_e .
```
Each q_e is exclusive to its own tag, so the square classes a_e are independent by valuation at those primes. Consequently K has degree 2^|E| and the α_S are a basis, also of R over Z. The single algebraic number P_T(α) determines the entire marked path support, without using Schanuel. This substitute is only for bounded-degree squarefree data: its powers satisfy α_e²=a_e and are not free transcendental marks. Also, any faithful Q-linear read of the **entire** squarefree coefficient space into one number field needs field degree at least 2^|E|. This degree cost is not a lower bound for special finite tournament families or for nonlinear encoders.

## Same generic field and reduced fiber, exact differing integral defects

Varying the odd depths m_e changes none of the field square classes. At ℓ every q_e has a local square root unit, so
```
K ⊗ Q_ℓ ≅ product of 2^(|E|−1) copies of Q_ℓ(√ℓ).
```
On the other hand the marked **order** has residue algebra R/ℓR ≅ F_ℓ[ε_e]/(ε_e²). Its reduced fiber is just F_ℓ; reduction to that smaller observer erases every nonconstant Hamilton monomial. The unreduced fiber still separates every squarefree coefficient modulo ℓ.

There is an exact comparison to the normalized ℓ-adic lattice. Label the 2^(|E|−1) branches by the signs of the square roots relative to one fixed root. In each branch α_S has the form
```
unit · character_S(signs) · ℓ^floor(sum_(e in S) m_e / 2) · (√ℓ)^(|S| mod 2).
```
The sign-character basis change is invertible over Z_ℓ, since ℓ is odd. For each character of the relative signs there are exactly two subsets S (differing by the reference slot), and their parities differ. The two basis elements 1,√ℓ are an integral basis in every normalized branch. Thus the exact Smith exponents of the inclusion of the marked order into the normalized lattice are
```
{ floor((sum_(e in S) m_e)/2) : S⊆E }.
```
The ℓ-index exponent is 2^(|E|−2)(Σ_e m_e−1); both this and the trace determinant can agree while the distribution differs. For two slots, depths (1,5) and (3,3) have the same index exponent five and the same generic field and residue algebra, but inclusion Smith exponents (0,0,2,3) and (0,1,1,3). Thus even retaining total comparison cost misses a graded part of the same-frame defect.

## The exact cost of reading the ordinary Hamilton count

Use τ=2^(−|E|) Tr_(K/Q). In the marked monomial basis τ(α_S α_T)=0 if S≠T, and a_S=∏_(e∈S)a_e if S=T. Hence the dual element for the ordinary count on Hamilton path slots is
```
D = sum over all possible distinct directed Hamilton path monomials α_S / a_S,
H(T) = τ(P_T(α) D).
```
For a chosen family of path monomials this is the least-cost trace representative on their linear span: any other representative must have exactly the same coefficients on those slots, by the diagonal Gram calculation. The least ℓ-power needed to scale such a representative back into the marked order is exactly
```
max over the allowed paths P of sum_(e in P) m_e.
```
For uniform unit depths m_e=1 on an n-vertex board this cost is n−1. This is a denominator statement in the marked order, not a claim that ordinary integer counting requires that much precision in every conceivable representation. It shows a precise separation: a faithful observer of the path support is available, yet recovering the unweighted statistic through its integral dual carries a marked path-dependent budget. None of this produces the tournaments needed for the remaining Chan–Pak integers, or a height estimate on a global shtuka comparison.
