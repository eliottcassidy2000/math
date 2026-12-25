# Adaptive parity at fixed scores has the same leading n²/4 tariff as fixed banks

This closes the asymptotic constant left by the [affine seven-site lower bound](https://github.com/eliottcassidy2000/math/commit/39d5dbffdd8a3306542e0274f08247ccac9a8a3a) and [Lagrange's all-order packing extension]. Exact finite-order equality beyond seven remains open.

Let M=binom(n,2). There exists a labeled tournament T on n vertices, regular for odd n and near-regular for even n, such that **every** parity certificate on its named score fiber requires at least
```
M - n²/4 - n^(3/2) sqrt(ln(2n))
```
edge reads. In particular the worst deterministic adaptive query depth, even restricted to one near-balanced named score fiber at each order, is n²/4−o(n²), matching the fixed-bank upper bound C(n,2)−floor(n²/4) to leading order. This is an instancewise certificate lower bound, so it applies even to an observer that knows which actual edges would be most useful.

## 1. The exact combinatorial obstruction is an odd directed cycle

Any unread directed odd cycle in the actual T can have every arc reversed, preserving all queried edges and all named outdegrees while changing the global product of signs. Consequently at termination the unread digraph U has no odd directed cycle.

Every strongly connected component of such a digraph has bipartite underlying undirected graph. To prove this, choose a root inside a component; assign each vertex the parity of any directed path from the root. If two paths to the vertex have different parity, append the same directed return path. The resulting closed walks have opposite parity; the odd one contains an odd directed cycle after repeatedly splitting at repeated vertices. Contradiction. Thus the parity label is well-defined, and every internal edge changes it.

Order the strongly connected components topologically. For an ordered partition S_1,...,S_r of the vertices and a two-coloring of each component, an odd-cycle-free U is contained in:
* all arcs of T directed forward between different parts,
* all arcs of T between opposite colors inside each part.
The latter contribution is at most Σ |S_i|²/4, regardless of orientations. This statement also covers singleton and empty color shores.

## 2. Random tournament certificate

For independently fair orientations on K_n, fix an ordered partition and a coloring. Let C=Σ_(i<j)|S_i||S_j| be the number of cross-part pairs, and X the number of forward arcs. Then X is Bin(C,1/2); Hoeffding's inequality gives
```
Pr[X>C/2+t] ≤ exp(-2t²/C) ≤ exp(-4t²/n²).
```
The C=0 case is deterministic. The number of ordered partitions is at most n^n (assign each vertex a part index in [n], allowing gaps), and all two-colorings add at most 2^n. Thus a union bound with t=n^(3/2) sqrt(ln(2n)) gives failure probability at most (2n)^(-3n).

On the complementary event, simultaneously for every ordered partition and coloring,
```
|U|≤ C/2 + t + Σ|S_i|²/4
   = n²/4+t.
```
Subtract from the full M arcs to obtain the certificate bound.

## 3. Keep the scores regular without losing the probability argument

An elementary count suffices to avoid an unjustified assertion about regular orientations. If n is odd, d=n−1 is even. Pair the d half-edges incident to each vertex of K_n, arbitrarily and without orientation. There are ((d−1)!!)^n such joint pairings. A pairing decomposes the undirected edges into closed trails and has at least one Eulerian orientation obtained by orienting each trail coherently. For each fixed Eulerian orientation, exactly ((d/2)!)^n pairings are compatible: pair each incoming half-edge with one outgoing half-edge at every vertex. Double counting therefore shows the number of regular orientations is at least
```
((d−1)!!/(d/2)!)^n
= (2^(−d/2) binom(d,d/2))^n
≥ 2^M / n^n.
```
The final inequality uses the elementary central binomial lower bound binom(d,d/2)≥2^d/(d+1). Consequently the fraction of regular tournaments is at least n^(−n), greater than (2n)^(−3n). A regular tournament satisfying the simultaneous partition certificate exists.

For even n, start from an independent fair tournament on n+1 vertices and delete a specified vertex. The event that the larger tournament is regular has probability ≥(n+1)^(−(n+1)), and implies the residual n-vertex board is near-regular (degrees n/2 or n/2−1). The residual unconditional distribution is the independent fair tournament on n vertices, so its bad partition event has probability ≤(2n)^(−3n). Again the regular event has greater probability, hence a near-regular board satisfying the certificate exists. Its named score vector is now fixed and available to the observer; the odd-cycle reversal obstruction preserves that *same* vector.

## 4. Interpretation

The asymptotic adaptive question is answered without extrapolating the small-order census: the fixed-bank constant 1/4 is sharp, and one actual nearly balanced fiber forces it. It does not certify exact finite equality or an O(n^(3/2)) error without the square-root log factor. The bound is vacuous at small n, where the exact games remain useful.

The proof combines the archive [alternating score shadow](https://github.com/eliottcassidy2000/each-problem/commit/ad74c278cd0e20e79228624312f0129be0367fd4), [named affine microcosm](https://github.com/eliottcassidy2000/math/commit/39d5dbffdd8a3306542e0274f08247ccac9a8a3a), and the [paired observation distinction](https://github.com/eliottcassidy2000/math/commit/639f1788dc191163b3c43625366f79dd0872e91c). The new mechanism is an actual joint SCC partition certificate, not independent local odd-cycle checks. It also shows why a generic score observer cannot remove the leading quadratic parity read tariff even on almost-balanced boards. No Hamilton-count implication or unrestricted Chan–Pak result is claimed.
