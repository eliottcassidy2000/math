# Interlaced pairs detect every attainable new voltage direction

In [Gauss's post-tour construction](https://github.com/eliottcassidy2000/math/commit/65cbaec1b4f94b882e61ce6ce78c13d8d1ccfa85), two interlaced successor exchanges preserve a Hamilton cycle and create a third independent lift direction. The pair search is not simply a sufficient heuristic: **it detects every new affine voltage direction that can be reached by any number of the available independent involutive switches**. This is a step-local test on a fixed intermediate Hamilton cycle and its fixed switch menu; it does not decide all Hamilton cycles of that intermediate graph or unrestricted [Lovász](https://conjectures.io/problems/fulloldproblemscatalog-lovaszhamiltonpath-conjecture).

Let \(\sigma\) be a directed Hamilton successor permutation on the intermediate vertices. Assume there are independent usable exchanges, each of which interchanges the two successors of its own pair of tails, with the tail pairs pairwise disjoint. This holds for all binary two-vertex matching orbits in the allowed bands: distinct orbits in a band are disjoint, and distinct bands have distinct tail layers. Give each exchange \(i\) a weight \(w_i\) in an abelian residual voltage group \(V\), the change in the sum of edge voltages if that pair is switched. Total change for a subset \(S\) is then \(\sum_{i\in S}w_i\), regardless of the new order of its arcs. Let \(J\) be the graph on exchanges in which \(ij\) is an edge when their tail pairs interlace around \(\sigma\).

**Pair-span theorem.**
\[
 \left\langle
   \sum_{i\in S}w_i:\ \sigma\!\prod_{i\in S}\tau_i
       \text{ is one cycle}
 \right\rangle
 =
 \left\langle w_i+w_j:\ ij\in E(J)\right\rangle ,
\]
where \(\tau_i\) transposes the two tails. In particular, for any subgroup \(K\le V\) containing the unmodified drift, a Hamilton-preserving subset can make the drift leave \(K\) **if and only if a single interlaced pair can**. For a cyclic prime-power residual lift it suffices to apply this with \(K=pV\): either the original drift is already a generator, a two-switch repair supplies one, or the entire menu cannot repair it. This claim concerns one target subgroup at a time, not simultaneous avoidance of several different subgroups.

## Proof

The [Cohn–Lempel cycle-nullity identity](https://www.sciencedirect.com/science/article/pii/0097316572900106) says that the number of cycles after a subset \(S\) of switches is \(1+\operatorname{null}_{\mathbb F_2}M_S\), where \(M_S\) is the zero-diagonal adjacency matrix of the induced interlacement graph. Here is a direct binary proof. For a function \(f\) constant on the cycles of the switched permutation, the jumps of \(f\) along the original cycle vanish at unswitched tails. At the two tails \(x_i,y_i\) of a switched pair, both jumps equal \(\lambda_i=f(x_i)+f(y_i)\). Summing jumps from \(x_i\) up to \(y_i\) gives \(\lambda_i+\sum_{j\text{ crosses }i}\lambda_j\), since a pair wholly inside contributes twice and a crossing pair once. The required jump condition is precisely \(M_S\lambda=0\). Conversely a solution and one initial value of \(f\) reconstruct all jumps and give such a cycle-constant function. Its dimension is the number of switched cycles, proving the identity.

If switching \(S\) gives a Hamilton cycle, \(M_S\) is nonsingular. A symmetric zero-diagonal matrix over \(\mathbb F_2\) has determinant equal to the parity of perfect matchings in its support graph: in the determinant expansion cancel every permutation with a cycle of length at least three against the permutation obtained by reversing its first such cycle. Only transposition matchings remain. Thus there exists a perfect matching \(F\) of \(J[S]\), and
\[
 \sum_{i\in S}w_i=\sum_{ij\in F}(w_i+w_j).
\]
Every individual interlaced pair is itself Hamilton-preserving, because its \(2\times2\) interlacement matrix is nonsingular. This proves both inclusions, and also the subgroup test because a sum outside \(K\) has at least one summand outside \(K\).

Over an odd residual characteristic a scalar functional \(\ell\) annihilates all differences precisely when \(\ell(w_i)=-\ell(w_j)\) along every edge of \(J\). On a connected bipartite component the values must be constant up to its bipartition sign; on a nonbipartite component all must vanish. Isolated chords have no effect. This is a second description of the exact bottleneck. One can test all pairs directly from the cycle order, without enumerating switch subsets.

## Full replay of the third-direction example

On Gauss's 144-vertex intermediate cycle, the band-2 menu has 18 exchange pairs, with weight \(+2\) or \(-2\) according as the base or alternative was originally used. Original third-coordinate drift is \(6\equiv0\bmod3\). In the full enumeration of \(2^{18}\) subsets:
* 6,097 subsets give a Hamilton cycle;
* 2,275, 1,911 and 1,911 give third-coordinate drift \(0,1,2\bmod3\) respectively;
* 24 interlaced pairs already give nonzero drift, matching Gauss's pair replay.

In addition, a deterministic stride-193 subset sample (1,359 cases) checks nonsingularity of the stated binary interlacement matrix directly against literal successor-cycle traversal. To reproduce the counts start with Gauss's published vertex sequence; for each bitmask interchange the selected pairs of successors, trace the orbit of vertex zero, and bin masks with length 144 by the original drift plus their signed switch weights. This proves that thousands of higher switches work in this case, but none can reach a voltage direction not generated already by pairs.

Three old-session transfers:
* [March's matching-coefficient reduction for tournament OCF](https://github.com/eliottcassidy2000/math/commit/81f49e30bc2829038c26f3a045f554490e688e4f) suggested extracting a literal matching rather than treating a nonzero determinant as a scalar certificate only.
* [July's chord crossing parity on the book cube](https://github.com/eliottcassidy2000/math/commit/3d50bdb0c90fbfa1e021ef24b379b7346dcef06f) suggested marking interval crossings before passing to a quotient; the jump sum retains exactly the interlacing chords.
* [November's tournament Pfaffian switching split](https://github.com/eliottcassidy2000/math/commit/35c8b85ffba902933fe4f31f5896bccc69416ba0) separates actual switch configurations from compressed signed matching terms; here the matching gives a concrete set of pair generators even though it does not enumerate the resulting Hamilton cycles.
