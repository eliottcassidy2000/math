# Independent candidate bank: exact balanced memory-selection theorem

Source [000100](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000100-short-collisions-stb-bound/README.md) motivates distinguishing a large pool of candidates from a short selected list. Here is pure finite sampling geometry, not a precomputation or collision-finding method.

Choose X uniformly from N named positions. Before any candidate sample exists, encode X as one of M messages (1≤M≤N). Then independently sample a uniform T-subset Y of the N positions. Given the message and Y, select at most B of Y, 1≤B≤T≤N. The objective is the probability X is one of the selected positions.

Let N=M a+b, 0≤b<M, and define
    f(m)=E min(B, H_m),  H_m ~ Hypergeom(N,m,T).
**Exact optimum** over all encodings and decoders is
    P*=[(M−b) f(a)+b f(a+1)]/N.
Balanced cells of size a,a+1 attain this. Randomization cannot improve the optimum, because one may fix jointly all random seeds and maximize over deterministic protocols.

Proof. A deterministic encoder partitions N positions into cells. Conditional on a cell of size m and the independent candidate list, the target is uniform in the cell; one selects min(B,|cell∩Y|) of it, giving conditional probability min(B,H_m)/m. Averaging over cell probabilities m/N gives Σ f(m_i)/N. Include empty cells if needed. To prove discrete concavity of f, use nested marked sets of size m, m+1 and couple the sample Y. Increment of capped intersection is one exactly if the new marked point lies in Y and H_m<B. Hence
    f(m+1)−f(m)=(T/N) P(Hypergeom(N−1,m,T−1)<B).
This is nonincreasing with m, by coupling nested marked sets in the N−1 remaining sites. Thus smoothing every pair of cell sizes differing by at least two cannot lower the objective. All balanced partitions exist. Empty messages are allowed but cannot improve over a balanced allocation. This proves optimum including the degenerate regimes B=T and T=N.

For B=1, f(m)=1−binom(N−m,T)/binom(N,T), exact. Universal upper bounds P*≤min(T/N, BM/N) follow from f(m)≤min(B,Tm/N). These two budgets are asymptotically fused by the formula rather than choosing one at a time.

If B fixed, N,M,T tend to infinity with T/M→λ>0 and M/N→0, then H_{floor(N/M)}→Poisson(λ): mixed factorial moments (T)_s(m)_s/(N)_s tend to λ^s for each fixed s, and the standard Poisson limit also follows by direct ratios of successive probabilities. The same holds for the ceiling. Thus
    (N/M)P* → E min(B,Poisson(λ)).
For B=1 the interpolation is 1−exp(−λ), and at λ=1 the multiplicative coefficient is 1−1/e, rather than a sharp switch between the two raw budgets. This theorem handles a single hidden uniform target with independent candidate sampling; it does not address dependent or adaptively generated candidate sources.

## Old archive roots and peer bridge
- [corridor-compression-convex-versus-marked-valuation.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/corridor-compression-convex-versus-marked-valuation.md)
- [candidate-conflicts-prism-and-lost-witness-marks.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/candidate-conflicts-prism-and-lost-witness-marks.md)
- [catalan-wall-multi-quota-local-period.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-wall-multi-quota-local-period.md)
The marked corridor compression card distinguishes convex reports from realizable allocations; here every balancing step preserves a genuine partition. Candidate conflicts recovering the triangular prism warn that named selection can consume shared resources; this model explicitly makes the candidate sample independent. The Catalan multi-quota wall shows that a lattice period governs sufficiently deep interior but not boundary strata; our exact hypergeometric formula retains every boundary before taking Poisson scaling. Peer connection: the carousel's record-mass vs token-count relation is captured by the distinction between M message types, T candidates and B retained reports. The result is exact finite statistical geometry, not a proof of any open cryptographic conjecture.
