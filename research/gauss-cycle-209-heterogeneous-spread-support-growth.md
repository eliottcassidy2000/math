# 209 — Heterogeneous alphabet support growth with dependent erasures

Dec 23, 2026. Sequential directory pass 1/223 (random start 209). [Source 209](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000209-or-probabilistic-degree-real) proves real low-degree support expansion using an exponential Hamming Gram kernel, Hilbert rank, and sparse restriction rounds. Read intro, facts, entire growth proof, main OR reduction and parts of the rounds mechanism. The new result extends the growth lemma to heterogeneous finite alphabets, weighted monomial lengths, and dependent freeing without needing independent coordinate erasures.

## Theorem

Let X=∏_i Z/q_i, q_i≥2, with uniform measure μ. Fourier characters are indexed by s=(s_i), and J(s)={i:s_i≠0}. Let Q:X→C be nonzero and B=supp Q. Write F for the family of character supports having nonzero Fourier coefficient in Q. Let R be any random subset satisfying

    Pr[S⊆R] ≤ ∏_{i∈S} η_i    for every S⊆[n],

where 0≤η_i≤1. This is a containment condition, not independence. Cylinder B^R consists of points agreeing outside R with some point of B.

For arbitrary 0<ρ_i<1 put

    t_i=(1−ρ_i)/(1+(q_i−1)ρ_i),
    a_i=−log t_i,
    b_i=log(1+η_i(ρ_i^(-2)−1)),
    K_a=max_{J∈F} ∑_{i∈J}a_i,  K_b=max_{J∈F} ∑_{i∈J}b_i.

Then

    E μ(B^R) ≤ exp(K_a+K_b) μ(B).

For homogeneous alphabet q, interaction degree k=max|J| and uniform η, this is

    E μ(B^R)/μ(B) ≤ [(1+(q−1)ρ)/(1−ρ) · (1+η(ρ^(-2)−1))]^k.

For η≤q/8 taking ρ=(η/q)^(1/3) (or using a limiting value if η=0) gives exp((2+1/q)k q^(2/3)η^(1/3)). In the binary case this has the source's small-η exponent; using its tanh choice recovers the exact source bound exp(3kη^(1/3)). The estimate includes *uniform fixed-size* R, since Pr[S⊆R]=(r)_{|S|}/(n)_{|S|}≤(r/n)^|S|.

### Proof

1. Tensor Gram. Assign to x a unit vector v_x whose s-coordinate is sqrt(w(s))χ_s(x), where w(s)=exp(−a(J(s)))/Z, Z=∏(1+(q_i−1)t_i). Summing the characters of each cyclic alphabet gives

    ⟨v_x,v_y⟩=∏_{i:x_i≠y_i}ρ_i,  E v_xv_x*=diag(w).

Let Π project onto span{v_y:y∈B}, and g(x)=||Πv_x||².

2. Weighted Hilbert count. Let P_u consist of Fourier functions with supports of a-cost≤u, and N(u)=dim P_u. Multiplying by Q maps P_u into P_(u+K_a), because the product of two characters has support within their union. Its image dimension is the rank h(u) of restriction of P_u to B. The image is zero outside B, and the projection onto P_(u+K_a) has constant diagonal N(u+K_a)/|X| since characters have modulus 1. Thus h(u)≤μ(B)N(u+K_a). The principal block of Π on coordinates with a-cost≤u has rank at most h(u) and eigenvalues in [0,1]. Consequently its diagonal sum is bounded by the same quantity. Integrate against e^(−u)/Z for u≥0 and use

    ∫_0^∞ e^(−u)1[c≤u]du=e^(−c).

This yields E g ≤ μ(B) e^(K_a), with the nonnegative omitted initial segment after the shift discarded. This is a continuous-weight version of source 209's integer Hilbert staircase.

3. Minimal escape. For each x and each freeing set where escape is possible, choose a witness y∈B minimizing the set S of changed coordinates under inclusion. Its two-choice subcube (x_i or y_i on S) has Q nonzero only at the all-changed corner. That Boolean restriction has degree |S|. Hence S lies in some Fourier support J∈F: if no expanded character involved all coordinates in S, the top Boolean coefficient would vanish. In particular ∑_{i∈S}b_i≤K_b. Write σ=Pr[x∈B^R] and define

    u=E_R[1[escape](∏_{i∈S}ρ_i^(-1))v_y].

Then u lies in the span and ⟨u,v_x⟩=σ. For two independent *draws of the freeing set*, not independent coordinates within a draw, the normalized Gram inner product is at most ∏_{i∈S∩S'}ρ_i^(-2), even if two chosen alternative letters differ on a shared coordinate. Since S'⊆R',

    E_{R'}∏_{i∈S∩R'}ρ_i^(-2)
    =∑_{L⊆S} Pr[L⊆R']∏_{i∈L}(ρ_i^(-2)−1)
    ≤∏_{i∈S}(1+η_i(ρ_i^(-2)−1))≤e^(K_b).

Thus ||u||²≤σ e^(K_b), and Cauchy–Schwarz gives σ≤e^(K_b)g(x). Average over x and combine with Step 2.

For the explicit homogeneous estimate use log t^(-1)≤(q+1)ρ when ρ≤1/2, and log β≤η/ρ². The prescribed choice gives the displayed bound.

## Sharp model and dependence distinction

If B is a subbox that fixes one letter in each of k coordinates, its indicator has interaction degree k and cylinder growth ratio equals E∏_{i∈R∩J}q_i. Under independent η_i this is exactly ∏_{i∈J}(1+(q_i−1)η_i). Under a fixed r-subset it is ∑_{L⊆J}(r)_{|L|}/(n)_{|L|}∏_{i∈L}(q_i−1). The containment bound controls this exact model, whereas marginals alone do not capture it: a common random switch that frees all n coordinates with probability η has Pr[S⊆R]=η even for |S|>1 and can expand a degree-k singleton by 1+η(q^k−1). Thus replacing the spread hypothesis by marginals alone cannot retain a dimension-free small-η bound of the stated rate.

## Tournament dictionary and historical joins

A labelled tournament is a product of binary arc alphabets; the same proof applies without change to a p-choice superclass on each pair, and to mixed alphabets recording multiple local charts. A random fixed-size arc-change budget is allowed. The interaction-degree condition concerns a specified predicate's Fourier expansion on labelled boards, not arbitrary low-degree dynamics on unlabeled metagraph nodes. For example, a predicate involving only one named pair has exact subbox expansion; an isomorphism-class indicator may have much higher degree.

- [Recamán visited bitmap hidden from Hamilton counts and automorphism groups](https://github.com/eliottcassidy2000/math/commit/c3c388aa782a4cbba1cf6206a041426da4a9cc33): named six-vertex blocks preserve the whole bitmap. The new theorem gives a price for freeing fixed-size subsets of named blocks when the tested predicate has low interaction cost, rather than treating H as sufficient.
- [July toothpick recursion and transitive-star census](https://github.com/eliottcassidy2000/math/commit/729c2a8c96ba5f41c4373ef3dc72f35ec436ed15): its gap classes supply a nonuniform natural cost per arc. The weighted Hilbert filtration retains these costs simultaneously, rather than collapsing to a single maximum degree.
- [Square-sum rail Latin grid](https://github.com/eliottcassidy2000/math/commit/4adf3c8a15de2b68d13d2d5caf96c46df5396012): order-14 phase exceptions split across 2 and 7. Mixed q_i alphabets let the two component types pay their own costs; no implication for a degree-57 graph.

The [weighted Witt packing atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/d0fb5757f77ea71edf6a295b2b3abaa16d56a2de) likewise needs the whole ordered prefix dimension, not merely one rank; here integrating the entire weighted dimension profile replaces integer layers. This is an independent extension of the support-growth lemma, not a claim of new OR lower bound beyond source 209 nor a solution of Gilbreath.
