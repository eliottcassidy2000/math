# Even a fully observed side branch cannot always align two best tilts

**Proved.** There is a strict exponential improvement over the per-edge worst-tilt bound for an explicit range of asymmetric binary channels, even for unlimited prior reads. This concerns a *conditional* new-leaf influence, not the sharp reconstruction threshold.

This is complementary to [Hardy's empty-run contraction](https://github.com/eliottcassidy2000/math/blob/88e42ebd418498defbef6f6e4eeacb1c1f7dbf03/research/hardy-broadcast-empty-runs-tighten-adaptive-contraction.md) (a fork is absent), [Shannon's branch-witness budget](https://github.com/eliottcassidy2000/math/blob/1cffd368e4758fbc6513088787073ced7862382e/research/shannon-asymmetric-broadcast-branch-witness-budget.md) (a fork must be hit), and [Kaczynski's depth cost](https://github.com/eliottcassidy2000/math/blob/1aa0fb382b6e22b6ae895869027def037e8e4f50/research/tree-broadcast-tilt-cost-and-low-budget-adaptive-exponent.md) (hitting deep forks can be expensive). The obstruction here applies even if every fork has arbitrarily much evidence.

## Exact two-edge bound

Let K have rows (a,p),(q,b), where a=1−p, b=1−q and λ=ab−pq>0, all entries positive. Consider d-ary broadcasting and a next unread leaf after any exact-leaf adaptive history. Each side subtree at an internal node of its path gives a likelihood pair, one for each possible bit at that node. After passing through its first edge the likelihood ratio (node 1 over node 0) is in [q/a,b/p]: it is (q+bz)/(a+pz) with z≥0. Empty observations give ratio 1. Thus the combined side ratio r at the middle vertex of any two-edge block is in the interval
```
J = [(q/a)^(d−1), (b/p)^(d−1)].
```
The block transfer is K diag(1,r) K, up to diagonal factors at its ends. For a positive 2×2 transfer M with positive determinant, its projective coefficient is c(M)=(sqrt(1+T)−1)/(sqrt(1+T)+1), where T=det(M)/(M₀₁ M₁₀). This is the maximum derivative of the induced log-odds map, obtained by differentiating the fractional-linear expression; left and right positive diagonal scalings preserve c. For our block the determinant is λ²r, and the product of off-diagonal entries is pq(a+br)². Hence the optimal relaxed coefficient is
```
r* = median(inf J, a/b, sup J)
γ  = (sqrt(1+T*)−1)/(sqrt(1+T*)+1),
T* = λ² r* / [pq(a+b r*)²].
```
Indeed r/(a+br)² increases up to a/b and decreases after that. Without the compatibility constraint (r>0 arbitrary) its maximum yields exactly ρ² for ρ=c(K): substitute r=a/b and use λ²+4abpq=(ab+pq)². In particular γ<ρ² iff a/b lies strictly outside J. The interval is a relaxation; its endpoint need not be realizable by observations at the prescribed leaf depth.

## Composition and a witness

Given a fixed adaptive transcript the selected addresses add no condition beyond their labels. Tree factorization leaves precisely one unary side factor per path vertex. Group the path into adjacent pairs, treating factors at the pair boundaries as diagonal scalings. The finite-width [affinity argument](https://github.com/eliottcassidy2000/math/blob/de60d094c5169957acafa36ad9595a3f0cb9f13c/research/heraclitus-adaptive-tree-untilted-suffix-odds-affinity.md) now applies with
```
e = γ^(floor(n/2)) ρ^(n mod 2).
```
For a budget m the transcript TV is at most sqrt(1−(1−e²)^m). In particular the per-read exponent improves uniformly when γ<ρ², and m=o(γ^(-n)) cannot give constant advantage. No independence of sequential answers is required.

For d=2, p=1/4000 and q=99/100, the desired middle ratio a/b=3999/40 is above the side ceiling b/p=40. The relaxed bound gives γ≈0.496659<1/2, whereas ρ²≈0.530128>1/2. The strict inequalities can be checked by rational arithmetic using T*<8 and λ²>32 abpq, respectively (the latter is equivalent to ρ²>1/2). Thus using all leaves in the hard-budget bound tends to zero here, whereas charging every edge independently does not show that. This is **not** a new nonreconstruction point: the elementary bound using dλ<1 already covers the example. Its purpose is a hostile control for saturation of the tilted-edge exponent, even when observations are unlimited.

The [cross-fold seams atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/cross-fold-seams/README.md) makes the corresponding distinction between two independently viable local reads and one admissible middle mark. These likelihood intervals do not transfer as probability estimates to a prime wheel.
