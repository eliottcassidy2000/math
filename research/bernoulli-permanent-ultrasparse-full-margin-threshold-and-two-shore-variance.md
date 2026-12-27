# Bernoulli permanent variance capture: the ultra-sparse full-margin threshold and the two-shore additive read
2026-12-27. Refines [scalar total-edge observer](https://github.com/eliottcassidy2000/each-problem/commit/ade234c70132f9b71075189f3f425918834aa1a8). This is about normalized explained variance, not probability a matching exists or a complexity claim.

Let G have independent Bernoulli(p) edges on n by n bipartite sites, X=permanent (# perfect matchings), P original law, μ=E_P X=n!p^n. Let M be the entire row and column degree bank, and OCR_M=Var(E[X|M])/Var X. Since independent row and column label permutations preserve X and P, this conditional mean only depends on the two sorted degree multisets. Hence named and anonymous full-margin OCR coincide.

## 1. Exact ultra-sparse scale (new)
**Uniformly as np→0, OCR_M=(1-p)^(n²−n)+O(np).** In particular, when n²p→λ in [0,∞], the limit is exp(−λ), with exp(−∞)=0. Thus full margins have perfect capture again if p≪n^(−2), even while the total-edge count loses essentially everything there. Between p≪1/n and p≫1/n² they lose everything. This does NOT resolve the full-margin threshold at intermediate or critical p~n^(−1/2).

Proof via size-biased law Q, dQ/dP=X/μ. It is exactly: choose a uniform perfect matching, force its n edges and independently sample all other edges at p. Under Q, X≥1, and
E_Q(X)=Σ_{k=0}^n binom(n,k)D_k p^k,
where D_k is derangements on k sites (relative to the planted matching). Since D_1=0 and binom(n,k)D_k≤n^k, for np→0, E_Q(X−1)=O((np)²). Also μ≤(np)^n→0. If m(M)=E_P[X|M], then
OCR_M=[E_Q m(M)−μ]/[E_Q X−μ],
because E_Q m=E_P(Xm)/μ=E_P(m²)/μ. Conditioning Q on M further implies E_Q[X|M]=E_P[X²|M]/m≥m on its support; thus for any margin-measurable event E, E_Q[m 1_E]≤Q(E)+E_Q(X−1).

Under Q, the total surplus edge count K=|E(G)|−n has Bin(n²−n,p) law. At K=0 all degrees are 1, so m=1 exactly. We prove E_Q[m 1_{K≥1}]=O(np).

Given labeled margins r_i,c_j with total e=n+K, original P makes all simple graphs with these margins uniform. Pair e distinguishable row stubs to e distinguishable column stubs uniformly, then condition on simplicity: each simple graph with the margins has exactly ∏r_i!∏c_j! presentations, so uniformity holds. In the unconditioned configuration each perfect vertex matching has at most ∏r_i∏c_j choices of its stub edges, and probability 1/(e)_n for each specified disjoint set. The union bound gives
m ≤ [n! ∏r_i∏c_j / (e)_n] / Pr_config(simple)
≤ [4^K / binom(n+K,K)] / Pr_config(simple),
since all degrees in Q are positive, ∑(r_i−1)=∑(c_j−1)=K and integer d≤2^(d−1). For K≥1 and K≤n/8 the factor 4^K/binom(n+K,K)≤(4K/n)^K≤4K/n (using binom(n+K,K)≥(n/K)^K).

The configuration failure probability is at most expected pairs of parallel edges:
[Σ r_i(r_i−1) Σ c_j(c_j−1)]/[2e(e−1)].
Directly count pairs of row stubs, pairs of column stubs, and the two possible pairings. Under Q each row degree has law 1+Bin(n−1,p), so both sums have expectation O(n·np) for np≤1/2. By Markov, with Q-probability 1−O(np) both sums ≤n/2, hence the configuration simplicity probability exceeds 1/2 (for n sufficiently large). Also K≤n/8 except Q-probability O(np), by E_Q K=(n²−n)p. On the good event with K≥1, m≤8K/n and its Q-mean is O(np). On the bad, margin-measurable event use E_Q[m 1_E]≤Q(E)+E_Q(X−1)=O(np). This proves the estimate. Substituting E_Q m=(1-p)^(n²−n)+O(np) in the exact OCR relation proves the uniform statement. In particular this argument does not need asymptotic enumeration for high degrees, only a direct configuration first moment.

## 2. One-shore capture and explicit joint additive estimator on the other density scale
Define normalized Y=X/μ and a=(1−p)/p, N=n². R=E[Y|all row degrees]=∏ r_i/(np) by independent rows conditional on degrees. C similarly, T=E[Y|K_total]=(K_total)_n/[(N)_n p^n]. All three means are 1. Write
S=E Y²=Σ_{j=0}^n a^j/j!,
R2=E R²=E C²=(1+a/n)^n,
T2=E T²=Σ a^j/j! · (n)_j²/(N)_j,
RC=E RC=Σ a^j/j! · [(n)_j/n^j]².
Last identity: R averages products over one chosen cell per row, C over one per column. Their intersection is a partial matching. The j-th binomial overlap moment is (n)_j²/(j! n^(2j)) since any j disjoint positions by rows and columns can belong to both choices with probability n^(−2j). This is the physical row-column overlap, not treating these two functions as independent.
By projection E(YR)=R2, E(YC)=R2, E(YT)=T2; E(RT)=E(CT)=T2 because total is a function of either margin. Let Z=R+C−T, a joint-margin measurable unbiased observer. Its exact MSE (not the full-margin optimum) is
E(Y−Z)²=S−2R2−T2+2RC.
All sums include j=0, which cancels. Full OCR≥1−MSE/(S−1). Row-only OCR=(R2−1)/(S−1).

For p fixed, put r_j=(n)_j/n^j, t_j=(n)_j²/(N)_j, s_1=j(j−1)/2, s_2=j(j−1)(2j−1)/6. Then log r_j=−s_1/n−s_2/(2n²)+O_j(n^−3), log t_j=2log r_j+s_1/n²+O_j(n^−4). The coefficient in MSE is 1−2r_j−t_j+2r_j²=(s_1²−s_1)/n²+O_j(n^−3). Dominated limit in the factorial sums follows by restricting j≤n^(1/8) for Taylor error bounded by a fixed polynomial in j divided by n³ and bounding the remaining factorial tail by o(n^−2); factors ≤1. Since under Poisson(a), E[(s_1²−s_1)]=a⁴/4+a³, we obtain
**(1−OCR_M) ≤ [e^a(a³+a⁴/4)/(e^a−1)]/n²+o(n^−2).**
This is an exact leading residual for the explicit estimator, not an equality for full margins. The scalar observer had residual a² e^a/((e^a−1)n); the row-only coefficient is half of it. The two-shore correction cancels the first-order deficit.

At p sqrt(n)→λ∈(0,∞), a/sqrt(n)→1/λ, use the Poisson factorial sum with j near a. Then R2/S→r=exp(−1/(2λ²)), T2/S and RC/S both →r² by the same falling-factorial logs (the total-edge denominator correction is o(1)). Therefore
row-only OCR→r, and full margins have liminf OCR≥2r−r²=1−(1−r)²,
achieved as a limit of the explained fraction 1−MSE/VarY for Z. In particular at λ=1 the total captures e^−1≈.36788, row r≈.60653 and explicit joint additive read ≈.84518. This is a lower bound for full margins, not a proof that they attain only this or that the dense-side threshold is unchanged.

## 3. Finite replay and scope
Every binary board at n=2,3,4 (16+512+65536=66064 boards) was grouped by sorted row/column margins; all 12 combinations of p∈{.01,.1,.5,.8} and n checked. Exact combinatorial overlap MSE expression agreed with direct probability-weighted enumeration. Example n=3 p=.5 full OCR=.97, Z's explained fraction=.92504409; n=4 p=.5 full=.96078290, Z=.93765422. At p=.01: n=3 full=.98847626, n=4 full=.96221705, unlike Z, illustrating the rare-event information that the additive read misses. No finite small-n extrapolation is used in either asymptotic proof.
Primary context on fixed-degree permanent enumeration: [Asymptotic enumeration of constrained bipartite, directed and oriented graphs by degree sequence](https://www.sciencedirect.com/science/article/pii/S0166218X26005147); our low-surplus bound above is elementary and does not use that enumeration.

## Archive connections
- [March random marginal comparison](https://github.com/eliottcassidy2000/math/commit/d2bd4b7208da3066dc66a2ea6186048b4fd04f7a) and [exact scalar permanent observer](https://github.com/eliottcassidy2000/each-problem/commit/ade234c70132f9b71075189f3f425918834aa1a8): two distinct sparse scales are now proven for total versus full margins.
- [Page-aware transport](https://github.com/eliottcassidy2000/math/commit/600a1f86c01b7fa65650e9d3cf2dcc88137e6b86) retains the without-replacement literal pairing; [exact weighted successor](https://github.com/eliottcassidy2000/abstract-structures/commit/c79d8033b0d6b2b7777fa7ae5cf444c8ce1cd350) and [permanent successor translation](https://github.com/eliottcassidy2000/translations/commit/c88d710b8127881922f52db20597ddc75ce43749) separate scalar weight from actual assignments.
- [Critical Collatz terminal carry bridge](https://github.com/eliottcassidy2000/math/commit/2c604e195a7ffc3f1e8b2421abe08932f97389f2) is another conditioned-count vs unconditioned path comparison; the present Q plant is a different probability law, not a single trajectory argument.
- [Exact seven-founder two-port second-color transfer](https://github.com/eliottcassidy2000/math/commit/8cf69ac9be3d05b4a80f8342a5a5f4ab2df5b2b6) also exposes the non-independence of two literal shores.

Next: the full conditional variance at p~n^(−1/2) or the gap between n^(−1) and n^(−1/2); we have not derived a global monotonicity or phase diagram. No implication for permanent computational complexity, Collatz or Gilbreath.
