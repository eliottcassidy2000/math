# Exact optimum for near-complete nonadaptive comparison banks: omit a matching

Cauchy · ordered cycle 85/223 (000044 manifest-only; independent pure mathematics).

Cycle043 showed that for one unknown linear quotient of m named vertices, a nonadaptive comparison bank G allows unique recovery of a uniformly random true total order exactly when all its consecutive unordered pairs are in G. Success probability is the number of *oriented* Hamilton paths in G divided by m!. We now solve the exact near-complete budget.

**Theorem.** Let G be an undirected graph on n≥2 vertices having binom(n,2)−s edges, where 0≤s≤floor(n/2). The oriented Hamilton path count is maximized by deleting a matching of size s from K_n:
[
\boxed{H_{\max}(n,s)=\sum_{j=0}^s(-1)^j\binom sj 2^j(n-j)!.}
]
Equality holds only when the missing edges form a matching, up to relabeling. Thus for near-complete deterministic comparison banks the most useful queries are precisely those leaving missing comparisons vertex-disjoint; a uniform true order is then identifiable with probability H_max/n!. This is a sharp undirected Hamilton-path extremal statement, not a resolution of a tournament Hamilton-count conjecture.

## Proof via linear-forest contraction and alternating deficits

Write F=E(K_n)−E(G), |F|=s. In the uniform permutation of all vertices, for each missing edge consider the event that its endpoints are consecutive. If a set T⊆F of j edges is simultaneously consecutive it must form a linear forest: no degree≥3 vertex and no cycle can occur inside the adjacency path of a total order. If it is a linear forest with c nontrivial components, contracting each required path into one block gives 2^c(n−j)! oriented permutations, since each block can be oriented in two ways. Empty T is allowed. Inclusion-exclusion therefore gives
[
H(G)=\sum_{j=0}^s(-1)^j(n-j)!\sum_{|T|=j} w(T),
\quad w(T)=\begin{cases}2^{c(T)}&T\text{ a linear forest},\\0&\text{otherwise}.\end{cases}
]
With disjoint missing edges all w(T)=2^j, giving the claimed expression.

Define f(T)=1−w(T)/2^{|T|} in [0,1] and Δ_j=2^jΣ_{|T|=j} f(T). For a linear forest, let q be the number of pairs of incident edges (equivalently j−c), and f(T)=1−2^{-q}. If not linear forest, f=1. Crucial elementary inequality for every edge set T is
[
\sum_{e\in T}(f(T)-f(T-e))\le 2 f(T).
]
For a linear forest each edge e shares endpoints with d_e≤2 other edges, total Σd_e=2q. Its loss is 2^{-q}(2^{d_e}−1). For q=0 trivial, q=1 equality. For q≥2 use 2^{d_e}−1≤3d_e/2, giving total ≤2^{-q}3q≤2(1−2^{-q}). For a non-linear forest choose one minimal obstruction: three edges incident at one vertex, or a cycle of length l≥3. Deleting outside that obstruction changes nothing (f remains1). If deletion of an obstruction edge actually restores a linear forest, a star leaves two incident edges (loss≤1/2 per at most three edges) or a cycle leaves a path of l−1 edges (loss≤2^{-(l−2)} per at most l edges). Both total at most 3/2≤2. This proves the inequality without assumptions on F's other edges.

For |T|=j+1 it rearranges as (j−1) f(T)≤Σ_(e∈T) f(T−e). Summing over T⊆F and counting extensions yields
[
\Delta_{j+1}\le \frac{2(s-j)}{j-1}\Delta_j \quad(j\ge2).
]
Hence the weighted terms A_j=(n−j)!Δ_j satisfy
[
A_{j+1}\le\frac{2(s-j)}{(j-1)(n-j)}A_j < A_j \quad(2\le j<s,\ A_j>0),
]
because s≤n/2. The difference from the matching optimum is the alternating sum A_2−A_3+A_4−... (Δ_0=Δ_1=0). Pairing terms proves nonnegativity, and if F has any incident pair then Δ_2=2 times the number of incident pairs is positive, giving strict positivity. Conversely F matching makes every defect zero. This is a complete uniqueness proof, not an extrapolation of small censuses.

Quantitatively if s≥2 and F has A incident pairs, the matching gains at least
[
2A(n-2)!\left(1-\frac{2(s-2)}{n-2}\right)
=2A(n-3)!(n-2s+2)
]
oriented paths over F (if s=2 the A_3 term is zero and equality holds). Thus even the gap to optimum is controlled by named pair collisions. 

## Verification and consequence for comparison observers

Exhaustively tested all 26,373 missing-edge banks at n=2..8 and 1≤s≤floor(n/2), calculating by the exact subset contraction formula independently of the alternating bound. Every maximizer was a matching, with multiplicity n!/(2^s s!(n−2s)!) labeled banks. Selected values:
| n | missing s | banks tested | maximum H | maximizers |
|--:|--:|--:|--:|--:|
| 6 | 1 | 15 | 480 | 15 |
| 6 | 2 | 105 | 336 | 45 |
| 6 | 3 | 455 | 240 | 15 |
| 7 | 1 | 21 | 3600 | 21 |
| 7 | 2 | 210 | 2640 | 105 |
| 7 | 3 | 1330 | 1968 | 105 |
| 8 | 1 | 28 | 30240 | 28 |
| 8 | 2 | 378 | 23040 | 210 |
| 8 | 3 | 3276 | 17760 | 420 |
| 8 | 4 | 20475 | 13824 | 105 |

For s=floor(n/2), optimum identification probability tends to e^(−1): divide the exact matching sum by n!, apply dominated convergence using 2^j C(s,j)/(n)_j ≤ 1/j!·(2s/n)^j? More directly each factor (s−i)/(n−i)≤s/n≤1/2, giving bound1/j!, and for fixed j the term tends (−1)^j/j!. More generally if s/n→α∈[0,1/2], limit e^(−2α). This is a genuine Poisson limit for disjoint missing comparisons, with an exact finite optimality certificate.

The proven monotonic defect inequality survives for arbitrary F; alternating domination was used only in the feasible matching range. Beyond n/2 omissions a matching is impossible; the optimal sparse bank remains a separate extremal problem.

## Three archive bridges

- [March permutation adjacency covariance proof](https://github.com/eliottcassidy2000/math/commit/5f179c462fbd27e44dcd7a0eadb5ed3977284795): the old Hamilton-count variance calculation uses adjacent ascending/descending indicator interactions. Here the exact cluster contraction assigns full linear-forest interaction weights and an alternating defect recurrence, not only second moments.
- [March local/global metagraph Hamilton maxima and n6 traps](https://github.com/eliottcassidy2000/math/commit/c9c0c07eb5f4818aac4f9f2790094cb10af9d1d7): discrete greedy extremality need not hold after size changes. Our result does not assume unrestricted local improvement; the alternating deficit controls the global maximum under the near-complete comparison budget.
- [Summand graph complementary pairs and Zeckendorf/Pollock atlas](https://github.com/eliottcassidy2000/math/commit/892678d380afefece009d99b39445e2add9cb201): pair disjointness and overlap change the combinatorial census. Here missing pairs achieve maximum success precisely when their endpoint sets are disjoint; every pair overlap pays a provable global price.

Cycle043's weighted Hamilton success factor converts this immediately into an optimal named comparison design for a uniform hidden linear-node order. The result complements the peer parity/noisy-read budget work but concerns deterministic marks with no lies in this maximization (robust recovery has a different requirement). It also supplies a rigorously sharp contrasting undirected extremal theorem for the user's tournament Hamilton research, without identifying the two problems.
