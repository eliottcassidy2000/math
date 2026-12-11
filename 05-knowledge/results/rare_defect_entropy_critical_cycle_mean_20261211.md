# Rare-defect path entropy reads the cheapest switch cycle

**2026-12-11 · PROVED** in the idle-loop model below, with an independent integer replay. Wildcard: graph harmonic analysis of rare exceptions in a finite-state algorithm. No transfer to a particular arithmetic game is claimed.

## The theorem

Take a finite directed multigraph. At every vertex add the same number q ≥ 1 of distinct, free **idle** loops. All other labeled edges are **switches**, with nonnegative integer costs c(e). A switch can itself be a loop; it remains distinguishable from the idle loops. Assume the switch graph has at least one directed cycle and every switch cycle has strictly positive total cost.

Let N(n,δ) be the number of labeled walks of n steps, over all starting vertices, with total cost ≤ δn. Put
```
α = min over directed switch cycles C of c(C)/|C| .
```
Let K be the spectral radius of the adjacency matrix (each entry counts its labeled edges) of the switch edges lying on cycles of mean α. Then for δ ↓ 0,
```
limsup_(n→∞) [log N(n,δ)]/n
 = log q + (δ/α) [log(1/δ) + 1 + log(Kα/q)] + o(δ).
```
The same expansion holds with liminf. In a strongly connected switch graph it also holds starting at any prescribed vertex. All logarithms are natural.

Thus the leading entropy reaction to rare errors measures the **cheapest mean cost of a switch cycle**. The next term measures the growth of paths confined to the cheapest cycles, not the degree or the total number of costly edges.

## Mechanism: a shortest-path reweighting and a sparse clock

Put B(z)_(ij) = Σ_(e:i→j) z^c(e) on switches only. The generating transfer matrix for all walks is qI+B(z), so multiplying this matrix propagates the length and cost statistics simultaneously. This is the walk-resolvent viewpoint of [THM-924, tournament walk reciprocity](../../01-canon/theorems/THM-924-walk-reciprocity.md), here with a cost variable and no tournament hypothesis. The rescaling below is the finite nonnegative, monomial-entry case of the tropical Perron mechanism in [Akian–Bapat–Gaubert](https://www.cmap.polytechnique.fr/~gaubert/PAPERS/RR-3450.pdf). The entropy conclusion is proved directly here.

Assign each switch length c(e)−α. There is no negative-length cycle. Add an auxiliary source with zero-length edges to every vertex and let h_i be the shortest distance from it. Every reduced cost
```
γ(e) = c(e)−α+h_i−h_j    for e:i→j
```
is nonnegative. A cycle has mean α iff all its reduced costs vanish. In the zero-reduced-cost graph, any edge internal to a cyclic strongly connected component lies on a zero-cost cycle. Edges between those components do not affect its spectral radius. Thus the spectral radius of its full adjacency is K, independent of the chosen permitted reweighting.

The matrix with entries Σ z^γ(e) is diagonally similar to z^−α B(z); as z goes to zero its entries converge to the adjacency of the zero graph. Spectral-radius continuity gives ρ(B(z)) = z^α(K+o(1)). Since B(z) is nonnegative, the spectral radius of qI+B(z) is q+ρ(B(z)).

**Upper bound.** For 0<z<1 every eligible walk has monomial weight at least z^(δn). Summing the weighted walks and taking their nth-root growth gives the upper bound
```
−δ log z + log(q+ρ(B(z))).
```
For a finite nonnegative matrix the sum of entries of its nth power has nth-root limsup equal to its spectral radius (the entry-sum norm is equivalent to a matrix norm). Take z=(qδ/(Kα))^(1/α) for small δ. Taylor expansion gives the stated right side.

**Lower bound.** Stay in a zero-reduced-cost strongly connected component of spectral radius K. There are at least a positive constant times K^m switch walks of length m from a fixed vertex there, by a positive Perron vector. Every such walk costs αm+h_end−h_start. Use m = floor((δn−C)/α), with C a fixed upper bound on that endpoint difference. Choose its m switch times among the n steps; the other n−m times each offer q idle labels. This gives at least const · binom(n,m) K^m q^(n−m) eligible walks. Writing p=δ/α, its logarithmic rate is H(p)+p log K+(1−p)log q, where H(p)=−p log p−(1−p)log(1−p). The expansion H(p)=p log(1/p)+p+O(p²) finishes the proof. From another start in a strongly connected switch graph, first attach any fixed switch path into the selected component; its cost and length are O(1), not a change to the asymptotic.

## Hostile example: keep the graph and its cost histogram

Use one idle loop per vertex. In the switch graph, a two-cycle and a three-cycle share exactly one branching vertex. Put a unit cost on four switches and a zero cost on the fifth.

* Free edge on the **two-cycle**: the cycle costs are (1,3), so α=1/2 and K=1. The coefficient of δ log(1/δ) is **2**.
* Free edge on the **three-cycle**: the costs are (2,2), so α=2/3 and K=1. The coefficient is **3/2**.

The unlabeled cost histogram and the ordinary unweighted graph are identical. The zero-cost path structure is not the same: placing the free edge on a shorter return buys more switches per paid defect. For a separate check on the second term, take two vertices with all switches costing one and switch adjacency either [[1,1],[1,1]] or [[2,1],[1,0]]. Each graph has four switch labels and α=1, but K is 2 in the first and 1+√2 in the second. These separate the order-δ terms even though the leading corrections agree.

The following exact replay counts the closed walks from the shared vertex, by literal dynamic programming and independently by ordering its two switch returns and then inserting idle loops. It compares all 31 coefficients through cost 30 at length 250.

```python
from math import comb
n, D = 250, 30

def literal(p, r):
    # Only the cost on each edge leaving 0 varies.
    edges = [[(1, p-1), (2, r-2)], [(0, 1)], [(3, 1)], [(0, 1)]]
    a = [[0]*(D+1) for _ in range(4)]
    a[0][0] = 1
    for _ in range(n):
        b = [[0]*(D+1) for _ in range(4)]
        for i in range(4):
            for k, v in enumerate(a[i]):
                b[i][k] += v
                for j, c in edges[i]:
                    if k+c <= D:
                        b[j][k+c] += v
        a = b
    return a[0]

def renewal(p, r):
    ans = [0]*(D+1)
    for a in range(n//2+1):
        for b in range((n-2*a)//3+1):
            cost = p*a+r*b
            if cost <= D:
                ans[cost] += comb(a+b,a)*comb(n,2*a+3*b)
    return ans

for p,r in [(1,3),(2,2)]:
    assert literal(p,r) == renewal(p,r)
assert literal(1,3)[30] > literal(2,2)[30]
```

**Loss ledger and next test.** The projection to (q,α,K) preserves these two terms and discards individual return destinations, endpoint phases, and the next corrections. It is not valid to use this formula unmodified if the zero-cost structure is anything other than the common idle clock plus an acyclic switch part. Next, replace idle vertices by genuine zero-cost recurrent components of the same Perron value. Test a one-way zero-cost bridge between two such components with one paid return: does the mean cost per circuit of the reduced component graph still give the entropy coefficient, or is a boundary return law another necessary input?
