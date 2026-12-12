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


## Exact lifetime at the first Newton carry for equal higher orders

[Gauss's first-carry calculation](https://github.com/eliottcassidy2000/math/commit/6b787a729ef7dd8e9a03f636600b3ef43c9a2c) detects the extra degree-p term at precision π^(p+1). At that precision the lifetime is still exact for G=(C_(p^A))^d, p odd and A≥2. Put n=p^A and Q=d(n/p−1). The last nonzero hidden power is
    r_max = Q + floor((d(p−1)+p)/(p+1)).
The nilpotence index is one more. This is for split-character uniformizer precision, not rational p^(p+1) precision.

Proof. Write t_i=g_i−1. Here v_π(p)=p^(A−1)(p−1)≥p+1, so modulo π^(p+1) the coefficient ring has characteristic p and the group algebra is the truncated polynomial ring t_i^n=0. Let M=(π,t_1,...,t_d). The additive Newton weights show that below total degree p+1 the only extra hidden directions are the degree-p Newton polynomials in one variable, one per coordinate. In detail, W differs from ordinary degree only when some b_i≥p. In degree at most p that can only mean b=p e_i, of weight 2p−1≥p+1. Since 1−ζ^j≡−jπ mod π² for 0≤j<p, its Newton polynomial agrees, modulo M^(p+1), with the homogeneous polynomial
    H_i=t_i^p−π^(p−1)t_i.
The Newton change of basis preserves ordinary total-degree filtration. Thus K=M^(p+1)+(H_1,...,H_d) exactly. Multiplying an H_i by a positive-degree monomial is already allowed in M^(p+1).

A product of r hidden terms expands into pieces with q factors H_i and r−q ordinary high-degree factors. Write q_i for the exponent of H_i. Since 2(p−1)≥p+1, only zero or one correction term can survive:
    ∏ H_i^(q_i) = t^(p q) − π^(p−1) Σ_i q_i t^(p q−(p−1)e_i).
Here p q means the coordinate vector (p q_i). If q_i≥n/p, a zero-correction term wraps past the truncation at t_i^n. A one-correction term can avoid that wrap only by correcting at the sole overflowing i with q_i=n/p. Its coefficient q_i is divisible by p, so that term vanishes too. Thus any nonzero piece has q≤Q. Every term has total degree at least p q+(p+1)(r−q)=(p+1)r−q, whereas the largest surviving total degree is d(n−1)+p. Therefore r≤floor((d(n−1)+p+Q)/(p+1)), the displayed bound.

For attainment take every q_i=n/p−1. The zero-correction term leaves t-capacity p−1 on each coordinate and π-capacity p. Choose a monomial in those remaining capacities of degree (p+1) floor((d(p−1)+p)/(p+1)) and partition its occurrences into degree-(p+1) factors. The term with no correction is nonzero and cannot cancel with any corrected term, which has strictly greater π-degree. This realizes the bound.

The first hidden-digit correction changes degree, but does not permit a completely full p-block to wrap into usable space: its would-be rescue term is killed by the coefficient p^(A−1). Higher carry levels require different arguments.
