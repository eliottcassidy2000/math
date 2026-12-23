# Weighted multicolor support growth under dependent erasure
2026-12-23, Hadamard.

Let X=product_i Z/q_i, q_i>=2, with uniform measure μ. Use complex product characters, and call the support of a frequency vector the set of its nonzero coordinates. Let Q be a nonzero complex-valued function with finite Fourier expansion, B={x:Q(x)≠0}. Let A run over the coordinate supports of frequencies with nonzero coefficient in Q. For R a set of free coordinates put B^R={x:some y∈B agrees with x outside R}.

Assume the random free-set law satisfies the inclusion bounds P(I⊆R)≤product_{i∈I}η_i for every I. This includes independent masks, sampling without replacement, and independent combinations of such banks. No independence of the actual indicators is needed.

**Weighted multicolor theorem.**
E μ(B^R) ≤ μ(B) exp(2 max_A sum_{i∈A}(q_i+1)^{2/3}η_i^{1/3}).
For a binary bank the sharper factor is
E μ(B^R) ≤ μ(B) exp(3 max_A sum_{i∈A}η_i^{1/3}).
The maximum is over actually present interaction supports, not all coordinates or even all subsets of the same size.

Proof. Choose 0<ρ_i<1 and t_i=(1−ρ_i)/(1+(q_i−1)ρ_i). Give each zero frequency at coordinate i unnormalized weight 1, each nonzero frequency weight t_i, and normalize their product by Z=product_i (1+(q_i−1)t_i). Let v_x have those square-root weights times the corresponding character at x. These are unit vectors with inner product product_{i:x_i≠y_i}ρ_i. Their averaged outer product is diagonal with the frequency weights. Put c_i=−log t_i, c(α)=sum over nonzero coordinates and D=max_A sum_{i∈A}c_i. Let V_B=span{v_y:y∈B}, Π its orthogonal projection, g(x)=||Π v_x||².

For r≥0 write P_r for the subspace spanned by frequencies of weighted cost at most r and N_r=dim P_r. Multiplication by Q maps P_r inside P_{r+D}: a product character's active support is contained in the union of the two supports. Its image has dimension equal to the rank of restriction of P_r to B. The image vanishes off B. Its orthogonal projector has diagonal ≤N_{r+D}/|X|, since the characters have constant absolute value and that is the diagonal of the projector onto P_{r+D}. Hence the restriction rank is ≤μ(B) N_{r+D}. The principal block of Π on frequencies of cost ≤r also has rank no greater than that restriction rank and eigenvalues in [0,1]. Thus its trace is bounded by the same quantity. Using e^{-c(α)}=integral_{c(α)}^∞e^{-r}dr gives
E_x g(x) ≤ μ(B)/Z ∫_0^∞ e^{-r}N_{r+D} dr ≤ e^D μ(B).
This is a weighted spectral dimension estimate, not a count of all physical coordinates.

For each fixed x and each R permitting escape to B, select an inclusion-minimal changed-coordinate set S⊆R and a witness y∈B. Restrict to the two-value cube between x and y on S; Q is nonzero only at its far corner. Its degree in this cube is |S|. More strongly, some nonzero original character term must touch every coordinate in S: terms missing any coordinate have zero full mixed difference on this cube, whereas Q's full mixed difference is nonzero. Thus S⊆A for some actual interaction support A.

Write σ=P_R(x∈B^R), u=E_R[1_escape (product_{i∈S}ρ_i^{-1})v_y]. Then u∈V_B and <u,v_x>=σ. For two independent draws R,R' (internal dependence allowed), their witness vectors give, after the two normalizations, an inner product at most product_{i∈S∩S'}ρ_i^{-2}. This is also at most product_{i∈S∩R'}ρ_i^{-2}. Expand this product as a sum of inclusion indicators. The assumed mask law gives the bound product_{i∈S}β_i, β_i=1+η_i(ρ_i^{-2}−1). Therefore ||u||²≤σ exp(max_A sum_{i∈A}log β_i), and Cauchy–Schwarz gives
σ ≤ g(x) exp(max_A sum_{i∈A}log β_i).
Combining with the preceding mean bound yields an exact tunable inequality:
E μ(B^R)/μ(B) ≤ exp(max_A sum c_i + max_A sum log β_i).

Choose ρ_i=(η_i/(q_i+1))^{1/3} for the multicolor case. Since ρ_i≤3^{-1/3}<3/4, −log(1−ρ_i)≤2ρ_i and log(1+(q_i−1)ρ_i)≤(q_i−1)ρ_i. Thus c_i≤(q_i+1)ρ_i=(q_i+1)^{2/3}η_i^{1/3}, while log β_i≤η_i/ρ_i² gives the same bound. For binary choose s_i=η_i^{1/3}, ρ_i=tanh s_i, so c_i=2s_i and log β_i≤η_i/sinh²s_i≤s_i. A zero η_i is handled by taking ρ_i↓0 in the inequalities. This proves both assertions.

**Applications to marked tournament and hypergraph tilings.**
- Exactly r of N arc coordinates freed uniformly satisfies P(I⊆R)=(r)_|I|/(N)_|I|≤(r/N)^|I|. Thus the binary theorem applies directly to fixed-budget erasures, not merely independent noise.
- If one group of arcs has q colors and another is binary, the relevant budget is the maximum sum of separate cube-root erasure prices on ONE observed interaction. The expensive coordinates need not be charged for terms that never touch them. For disjoint independent fixed-budget pools the same inclusion law applies.
- If every interaction lies within a single block, the maximum is the worst weighted block budget, not the sum of all block budgets. This supplies a certificate for a block-by-block gluing so long as the Fourier interaction restriction is actually verified.

This is a growth bound for supports over characteristic zero and a finite product of color alphabets. It does not imply identical bounds for arbitrary finite-field coefficient functions, nor a proof of a complexity-class separation or Gilbreath. The polynomial method's exact role is to forbid a minimal escape touching more coordinates than an actual nonzero interaction.
