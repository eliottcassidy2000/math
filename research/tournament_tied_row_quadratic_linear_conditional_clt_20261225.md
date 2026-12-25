# Tied tournament row conditional quadratic/linear CLT audit
2026-12-25. This verifies the variance and limiting distribution of Hadamard's proposed tied-pair derivative bracket (Slack message 1798208859.528049), not the entire derivative expansion or its conditional higher-shell estimate. See [random gradient](https://github.com/eliottcassidy2000/each-problem/commit/95e5181cfd39edac75ee905864b6a9312883e3f4) and my [tree–Hermite joint moment proof](https://github.com/eliottcassidy2000/math/commit/509de8a2a82d242a1f82c7f4cce6c79038f79d88).

For two marked vertices, let a_i,b_i be their independent fair outward signs on m=n−2 other sites. Condition on Σa_i=Σb_i. Write A=Σa_i, L_i=b_i−a_i, S₂=ΣL_i². Given L, the unmarked skew adjacency R is still independent fair signs, r=R1. Define
Q=Σ_i L_i(r_i²−(Rr)_i),
B=Σ_i L_i r_i.
Then E(Q|L)=E(B|L)=0 because ΣL_i=0. Q is a sum of named wedges at center j with coefficient 2L_j+L_i+L_k times R_ji R_jk; B an edge sum with coefficient L_i−L_j times R_ij. They are orthogonal.

Exact conditional variances:
Var(B|L)=Σ_{i<j}(L_i−L_j)²=m S₂.
Var(Q|L)=Σ_j Σ_{i<k; i,k≠j}(2L_j+L_i+L_k)²=(m−2)(3m−8) S₂.
For the latter, square and sum: center-only term 2(m−1)(m−2)S₂; cross term −4(m−2)S₂; end-only term (m−2)² S₂. This yields the formula.

Joint conditional Gaussianity can be proved uniformly for bounded L on all decks with S₂/m→2, using mixed moments. Each term is a tree support of one or two edges. In a connected cluster of t placements linked by shared edges, nonzero expectation forces each edge repeated at least twice. With e edges counted with multiplicity, the union uses at most e/2+1 vertices, compared with normalization exponent (e+t)/2. Thus t≥2 and equality requires t=2 identical supports. Different clusters sharing vertices lose at least one further power. All coefficients are bounded, so finite-moment diagrams with fewer vertices are O(m^−1/2) uniformly, without assumptions about the prescribed L pattern. Disjoint identical pairs give independent Gaussian Wick pairings, with exact leading variance factors above.

On the tied deck, P(tie) is Θ(m^−1/2) (difference sum of independent bounded lattice variables, equivalently equal binomial totals). The unconditioned #nonzero L has binomial(m,1/2), so exponential concentration divided by this probability still gives S₂/m→2. Given L, unequal a_i,b_i are fixed and sum to zero in A since ΣL=0; at equal sites the common sign is independent fair. Hence A/√m→N(0,1/2), independently of the two conditional modes. More formally integrate the uniform conditional characteristic-function limits over typical L and the independent equal-site signs. Thus jointly
(Q/m^(3/2), B/m, A/√m) → (√6 G1, √2 G2, G3/√2),
with independent standard normal G_i. In particular (Q−AB)/m^(3/2)→√6 G1−G2 G3. If the announced fourth-shell derivative expansion and tail bound hold, the actual normalized Hamilton edge-flip at tied rows has the corresponding limiting factor −4x with x=S_uv.

The conditional Gaussian quadratic term is *not* the same as a scalar-square or full triangle regression. Named bounded L changes the support weights but not the surviving diagram classes. This is a distributional result on tied random rows, not a deterministic classification of neutral flip fibers.
