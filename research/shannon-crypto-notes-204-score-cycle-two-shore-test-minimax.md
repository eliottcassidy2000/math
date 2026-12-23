# Exact low-query tester frontier for tournament score-parity codes

Circular pass 33/223. [Source 204](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000204-testable-codes-log-redundancy): read intro, window checks idea, and test proof. Independent exact finite parity-check geometry, not the construction of logarithmic-redundancy locally testable codes.

Let C be a score-parity fiber on K_n. A valid parity check is a cut δ(U); its number of queried arcs is k(n−k) where k=min(|U|,n−|U|). For a word with boundary discrepancy S of size s=2d, the query rejects iff |S∩U| is odd. By the all-pair matching theorem of pass202, d is exactly distance to C. Consider single random parity checks with perfect completeness and a HARD per-check arc budget B. By averaging over vertex permutations, optimal worst-case boundary soundness is achieved by an invariant distribution over cuts: that averaging cannot decrease a minimum over all boundary discrepancies of eligible sizes. For fixed k its rejection probability is
```
P_k(s)=(1−Σ_j(−1)^j C(s,j) C(n−s,k−j)/C(n,k))/2.
```
This gives an exact finite minimax LP for ANY budget and distance threshold: maximize z under z≤Σ_k λ_k P_k(s) for each eligible even s, λ_k≥0,sum=1 and k(n−k)≤B. Zero checks need never be used. Completeness means admissible check row lies in the binary cut space; arbitrary non-cut linear parity does not accept every word of the fiber.

## Complete two-shore solution
For n≥6, B=2(n−2) admits only shore sizes 1 and 2 (aside from zero). Their rejection laws are P₁(s)=s/n and P₂(s)=2s(n−s)/(n(n−1)). If the threshold is s≥s₀ (positive even), let s_*=2floor(n/2). An invariant mixed check using probability λ of stars and 1−λ of two-site cuts has a concave quadratic rejection in s, so its minimum over eligible even s is at s₀ or s_*. This replaces a large constraint bank by precisely two extremal shores. If P₂(s₀)≤P₁(s₀), λ=1 is optimal. Otherwise put a=P₁(s₀), b=P₂(s₀), A=P₁(s_*), B*=P₂(s_*). Then the unique maximizer (unless s₀=s_* in the trivial case) is
```
λ=(b−B*)/(A−B*+b−a),
z=b+(a−b)λ.
```
Proof: under the inequality b>a the small-shore term decreases with λ, the large-shore term increases, and at 0 the large-shore term is no larger (b≥B*) while at 1 the small-shore term is no larger (a≤A). Their intersection is the maximum of the lower envelope.

In particular threshold distance ONE, s₀=2:
- n even: λ=4/(n+3), best worst-case rejection z=4/(n+3). At the all-odd score boundary the two-site row is entirely blind, forcing the star mixture.
- n odd: λ=2/(n+1), best worst-case rejection z=4(n−1)/(n(n+1)). At the largest possible even boundary the two-site row has a small but nonzero rejection 2/n.

For budget n−1 only stars are allowed and the unique symmetric optimum is s₀/n. Comparison of the two levels gives an exact soundness gain and an exact odd/even distinction, not an asymptotic query estimate. For n5 the budget 6 permits stars and two-site cuts as well, but the statement above deliberately uses n≥6 so larger shore sizes never need consideration.

Archive:
- [adjacent-residue-windows-complementary-hits-and-negative-covariance.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adjacent-residue-windows-complementary-hits-and-negative-covariance.md)
- [constant-phase-potential-for-branching-prime-tapes.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/constant-phase-potential-for-branching-prime-tapes.md)
- [collapsing-dual-unique-visible-fiber.md](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collapsing-dual-unique-visible-fiber.md)
Adjacent residue windows: one fixed boundary links different queried cuts, so resampling the boundary would change the rejection geometry. Constant phase: the large even endpoint is a rigid blind phase for two-site queries; the star corrects exactly that lost sign. Collapsing dual directions: projecting onto the score discrepancy leaves one named fiber, and Hamming distance is its matching cardinality, not the total orientation weight. This complements the previous score-fiber [nearest-list polynomial](https://github.com/eliottcassidy2000/math/commit/b4e9962f5aed2cf0345bc70a7982ec9b47874c22) and peer [mod-four score phase](https://github.com/eliottcassidy2000/math/commit/66cedfb78a4c29a4061a49a7a2f932bcee8ac6a4).
