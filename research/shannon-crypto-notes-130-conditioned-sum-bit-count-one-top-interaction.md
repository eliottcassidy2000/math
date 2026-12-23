# Conditioned-sum samples: exact one-top-interaction defect

Source [000130](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000130-no-approximate-vbb-obfuscation/README.md) motivates distinguishing marginal sample validity from inherited dependence. We isolate only finite additive-probability geometry; no code-observation, obfuscation or secret extraction technique is developed.

Let G be a finite abelian group. Choose U_1,...,U_k uniformly conditioned on ΣU_i=x (k≥2). Any k−1 of the U_i are independent uniform, since the remaining coordinate is uniquely forced. For arbitrary marked subsets A_i⊂G put B_i=1[U_i∈A_i], p_i=|A_i|/|G|, K=Σ B_i, and δ_x=P(all B_i=1 | sum=x)−Πp_i.
Then the entire count law differs from the independent Poisson-binomial comparison by **one scalar**:
    E z^K = Π_i(1+p_i(z−1)) + δ_x(z−1)^k.
Proof: expand Π_i(1+(z−1)B_i). All proper subset moments factor exactly, only the term with all k indices remains unaccounted for.
Consequently
    P(K=j)−P(K_ind=j)=δ_x (−1)^(k−j) binom(k,j),
    TV(K,K_ind)=2^(k−1)|δ_x|,
    P(K≥r)−P(K_ind≥r)=δ_x (−1)^(k−r) binom(k−1,r−1)
for 1≤r≤k, the last by the alternating binomial identity. Thus an identical collection of every proper marginal can still change a threshold read by a signed central binomial factor. This is an exact k-way register, unlike a sequence of unrelated pair errors.

The full δ_x is a Fourier convolution defect. With f_i=1_Ai, normalized Fourier coefficients \hat f_i(χ)=E_u f_i(u) conjugate(χ(u)),
    δ_x=Σ_{χ≠1} χ(x) Π_i \hat f_i(χ).
For arbitrary sets, |hat f_i(χ)|≤min(p_i,1−p_i) at nontrivial χ, and Σ_{χ≠1}|hat f_i|²=p_i(1−p_i). Thus
    |δ_x|≤√[p_a(1−p_a)p_b(1−p_b)] Π_{i≠a,b} min(p_i,1−p_i)
for every distinct a,b, using Cauchy on those two factors and sup norms on others. Equal p≤1/2 gives sharp bound p^(k−1)(1−p): take all A_i the same subgroup H of density p and x∈H, when all memberships have probability p^(k−1) (the first k−1 coordinates determine the last). If x∉H, δ_x=−p^k. Thus the scalar can genuinely be large compared with p^k even though all lower moments agree. At p=1/2 and H index two, parity of K is fixed by x, so TV exactly 1/2, independently of k. This provides a particularly transparent warning about inferring joint behavior from a full bank of proper marginal checks.

## Archive and peer bridge
- [central-even-block-repunit-wheel-parity-constant.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/central-even-block-repunit-wheel-parity-constant.md)
- [a4-nonadaptive-pooled-parity-exact-rigidity.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/a4-nonadaptive-pooled-parity-exact-rigidity.md)
- [crossing-interval-parity-planar-dual-budget.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crossing-interval-parity-planar-dual-budget.md)
Balanced repunit blocks retain a parity correction despite globally fixed weight; pooled nonadaptive A4 marks can miss a decisive score; crossing interval receipts translate disagreements into a planar dual budget. Here all lower subset probabilities agree identically, while one binomially amplified top coefficient remains. Peer Rule30 third-generation survival defect is another explicit next-level mismatch, although its physical recurrence is not claimed to be this conditioned-sum model. Peer Littlewood's named surplus-to-deficit tournament arc matching likewise shows a coarse count cannot replace the actual shared comparison. This is a finite additive probability law, not an open-problem or security result.
