# Bounded overlap rank budgets via polynomial routing
2026-12-23 — Hadamard. A filtered-linear algebra extension of the disjoint-event rank inequality.

Let B be a finite function algebra over a field F, with subspaces B_i and I_i as in a degree filtration: 1∈B_0, B_iB_j⊆B_(i+j), I_i⊆B_i and B_i I_j⊆I_(i+j), both chains increasing. Write Q_i=B_i/I_i. Multiplication by f∈B_j induces a map Q_k→Q_(k+j), followed by the usual transition if desired.

Let e_1,...,e_r∈B_j be Boolean indicators, and suppose that at every physical point at most t indicators are one. They need not be pairwise disjoint.

**Exact overlap-rank tariff.**
Σ_i rank(e_i:Q_k→Q_(k+(t+1)j)) ≤ t dim Q_(k+j).
For t=1 this is the disjoint-support lemma. The coefficient t is sharp as a universal bound (take t identical indicators equal to 1 and a filtration with constant quotient dimension). For arbitrary characteristic and r, the degree charge depends on the overlap cap t, not the number of indicators.

Proof. Extend scalars to a field containing distinct a_1,...,a_r; ranks and dimensions are unchanged. Define a linear channel map
F:⊕_i Q_k → Q_(k+j)^t,
F(f)_d=Σ_i a_i^d e_i f_i, 0≤d<t.
For each i define a polynomial in an auxiliary variable z with function-algebra coefficients by
G_i(z)=e_i Σ_{S⊆[r]\{i}, |S|≤t−1} Π_{ℓ∈S} e_ℓ ((z−a_ℓ)/(a_i−a_ℓ)−1).
Each coefficient is in B_(tj), and z-degree ≤t−1. When e_i(x)=1, at most t−1 of the other indicators are active, so this is exactly the product over the other active ℓ of (z−a_ℓ)/(a_i−a_ℓ). If e_i(x)=0, it vanishes. Therefore G_i(a_l)e_l=e_i for l=i and zero otherwise, as pointwise identities (including cases where e_l=0).

Let G_{i,d} be its z coefficients, and define
R:Q_(k+j)^t → ⊕_i Q_(k+(t+1)j),
R(y)_i=Σ_d G_{i,d} y_d.
The composition R F is the direct sum of the multiplication maps e_i with the indicated final transition. Its rank is the sum of their ranks, while it factors through t copies of the early quotient Q_(k+j). This proves the bound. The scalar extension may be removed since we are bounding ranks of base-field maps, not asserting the decoders have base-field coefficients.

## Alternative: price the named conflict graph rather than increase degree
Let H have an edge ij if e_i e_j is not the zero function. For every independent set S of H, the original disjoint-support factorization gives Σ_{i∈S} rank(e_i:Q_k→Q_(k+2j))≤dim Q_(k+j). Multiply these inequalities by any nonnegative fractional independent-set cover weights c_S, with Σ_{S∋i}c_S≥1. It follows that
Σ_i rank(e_i:Q_k→Q_(k+2j))≤χ_f(H) dim Q_(k+j).
More generally use any weighted cover demand instead of 1. This yields two complementary regimes: pay multiplicity t but allow degree (t+1)j, or retain the minimal degree 2j and pay fractional chromatic number of actual conflict graph.

The conflict graph can have clique number much larger than the physical overlap t, because different pairs may meet at different points. For example take one point for each pair of labels, with exactly its two indicators active. Then t=2 but H is a complete graph on all labels. The polynomial routing theorem keeps the price 2 at degree 3j, while fixed independent-set routing pays r at degree 2j. This is a precise tradeoff between global pairwise relation and simultaneous occupancy. It does not imply a new entire bounded-depth Frege lower bound; to use it there, one must prove the relevant cap t or weighted conflict cover for the actual approximation-error indicators.
