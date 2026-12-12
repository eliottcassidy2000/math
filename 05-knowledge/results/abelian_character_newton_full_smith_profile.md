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


## Exact products at the first p uniformizer levels, even with mixed exponents

For A≥2 and 1≤k≤p the entire filtration nevertheless has a closed form. For a monomial t^b in the augmentation basis define
    S(b)=Σ_(i:a_i=A) b_i,       L(b)=Σ_(i:a_i<A) b_i.
At precision π^k the coefficient of t^b in the r-th hidden power can be exactly any multiple of π^e, where
    e=min(k,max(0,k·max(0,r−L(b))−S(b))).
The nilpotence index is consequently 1+L_max+ceil(S_max/k), with maxima obtained by b_i=p^(a_i)−1.

Proof. Put h_i=p^(A−a_i). For k≤p the Newton Smith criterion has the same truncated cutoff as ∑h_i b_i: below p we have w_p(b_i)=b_i, and any b_i≥p already reaches the precision bound. The Newton basis change and its inverse preserve this ordinary weighted cutoff because a term lost from Newton degree b_i to t-degree c_i is divisible by π^(h_i(b_i−c_i)); each node differs from 1 by a multiple of π^h_i. Thus K itself is the monomial ideal of weight at least k, assigning π weight one and t_i weight h_i.

Modulo π^k the group algebra is an actual truncated polynomial ring in t_i of degrees p^(a_i): every intermediate binomial coefficient in (1+t_i)^(p^(a_i))−1 is divisible by p, and v_π(p)=p^(A−1)(p−1)≥p. Products therefore only add exponents or vanish; no carry can produce a smaller monomial. To build t^b as a product of r hidden terms, distribute its tokens into r bins, providing missing weight from powers of π. Every t_i with a_i<A is a token of weight at least p≥k, so one token fills a bin and it is optimal to put large tokens in separate bins. All other tokens have weight one and can fill the remaining k·max(0,r−L(b)) spaces one at a time. The exact missing weight is the expression above before clipping at k, proving sufficiency and necessity. Taking b maximal gives the stated last nonzero power. The distinction from rational p^k precision is essential; p uniformizer levels need not reach even two rational digits.
