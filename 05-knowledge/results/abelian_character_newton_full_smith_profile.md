# Exact split character Smith profile on every finite abelian register

This extends the additive part of [elementary abelian Walsh seams](https://github.com/eliottcassidy2000/math/blob/1801b0f25defe437e0f040f301f8648ddf92d08b/05-knowledge/results/elementary_abelian_walsh_seams_exact_hidden_powers_20261212.md) from (C_p)^d to arbitrary abelian p-power cycles. It uses individual marked characters over a common splitting DVR, not the rational cyclotomic-sheet observer in [the mixed periodic Smith law](mixed_prime_power_hidden_ideal_all_smith_layers.md).

Let G=∏_i C_(p^{a_i}), A=max_i a_i, O=Z_p[ζ_(p^A)] and π=ζ_(p^A)−1. Evaluate an element of O[G] at every registered character. The **complete** list of Smith exponents of this square evaluation matrix is the multiset
    W_(b_1,...,b_d) = Σ_i p^(A−a_i) · w_p(b_i),
    w_p(b)=Σ_(m=1)^b p^{v_p(m)}
          = b + Σ_(t≥1)(p^t−p^(t−1)) floor(b/p^t),
for 0≤b_i<p^{a_i}. In particular, at precision π^k the exact number of hidden residue-field digits is Σ_b min(k,W_b). At exponent p (all a_i=1) this reduces to the Walsh multi-index weight.

Proof in one variable. Write z=ζ_(p^a) and order the nodes 1,z,...,z^(p^a−1). Use the monic Newton polynomials N_b(x)=∏_(0≤j<b)(x−z^j) as the input basis. Their evaluation matrix is lower triangular. At the node z^i with i≥b the valuation of the column-b entry is
    p^(A−a) Σ_(m=i−b+1)^i p^{v_p(m)}.
The factor in each summand comes from ζ_(p^{a−v_p(m)})−1, a uniformizer of the corresponding cyclotomic subfield; relative ramification multiplies its valuation by p^(A−a+v_p(m)). The consecutive window contains at least floor(b/p^t) multiples of p^t for every t. The first window 1,...,b realizes all these minima at once. Hence the diagonal entry of column b attains exactly p^(A−a) w_p(b), and every later entry is divisible by that power of π. Dividing each column by its claimed power gives a lower triangular unimodular matrix. The monic Newton basis was also unimodular. This proves the exact one-variable Smith profile. Tensor the evaluation matrices and their unimodular factorizations over all variables to obtain the displayed sum.

Equivalently the Newton coordinates are individually retained only after their stated depth: coefficient c_b is invisible when v_π(c_b)+W_b≥k. This is stronger than the determinant (sum of the W_b) or the largest depth. In the one-variable C₄ case over Z_2[i] the list is (0,1,3,4); at π² it gives five hidden residue digits, distinct from rational mod-2 sheet evaluation. For elementary abelian C₂² over Z₂ the list is (0,1,1,2). Equal group order therefore need not have the same integral character precision even before a hidden product is taken.

At first uniformizer precision π, every character reduces to the augmentation. The group algebra over the residue field is the truncated polynomial algebra in differences t_i=g_i−1 with t_i^(p^{a_i})=0, so the hidden ideal is precisely the augmentation ideal with nilpotence index 1+Σ_i(p^{a_i}−1). At higher precisions the elementary abelian product formula does not transfer merely by substituting these Newton weights: the Newton basis multiplication and its carries require a separate calculation. No cross-place absolute descent is asserted.
