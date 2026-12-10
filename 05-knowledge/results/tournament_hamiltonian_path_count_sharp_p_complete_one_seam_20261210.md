# Exact Hamiltonian-path counting in tournaments is #P-complete

December 10, 2026. A single polynomial-size tournament encodes a binary permanent in a leading padding coefficient. This is a one-query polynomial-time metric reduction (not parsimonious). It already works for strongly connected tournaments admitting a partition into three transitive blocks, with arbitrary orientations only between the two equal-sized outer blocks. This answers the counting-complexity question, not [the Chan–Pak range conjecture](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17).

**Construction.** Given an \(n\times n\) zero-one matrix \(M\), \(n\ge1\), take transitive \(n\)-vertex blocks \(B,A\), and a middle transitive block \(Z\) of size \(m\). Direct \(B\to Z\to A\). For \(a_i\in A,b_j\in B\), direct \(a_i\to b_j\) if \(M_{ij}=1\), and \(b_j\to a_i\) otherwise. If every row and column has a 1 and \(m>0\), the tournament is strong: each \(a_i\) reaches \(Z\) through some \(b_j\), and \(Z\) reaches each \(b_j\) through some \(a_i\). A matrix with an empty row or column already has permanent zero and can be dealt with directly, or sent to a fixed strong tournament and ignored by the decoder.

**Top mass.** In the [one-cut expansion](chan_pak_seam_matching_exact_growth_and_binary_classification_20261210.md), an auxiliary word using all \(n\) backwards arcs must be a concatenation of \(n\) ordered pairs \(a_i b_j\). The pairs constitute one perfect matching, and every order of those pairs is allowed in the auxiliary word (ghost forward contacts can be bridged by padding). There are exactly
\[
C=n!\operatorname{per}(M)
\]
such words. For each, ignoring the mandatory nonempty slots gives exactly \((n+1)^m\) assignments of the transitive pad vertices; their increasing order in each slot is forced. Enforcing all mandatory nonempty slots loses at most \((n+1)n^m\) assignments by union bound. Each word with fewer reverse transitions contributes at most \(n^m\). Since there are at most \((2n)!\) auxiliary words overall,
\[
\left|\frac{H(T_m)}{(n+1)^m}-n!\operatorname{per}(M)\right|
 \le (n+1)(2n)!\left(\frac{n}{n+1}\right)^m.
\]
No assumption of a perfect matching is needed for this estimate.

**Exact decoding.** Put \(K=(n+1)(2n)!\) and choose \(m=(n+1)\lceil\log_2(4K)\rceil\), using integer bit lengths if desired. Since \((n/(n+1))^{n+1}\le e^{-1}<1/2\), the error is at most \(1/4\). Round to the nearest integer, then divide by \(n!\). This uses polynomial-size integers and a tournament with \(O(n^2\log(n+1))\) vertices. It is deterministic and invokes the unmarked tournament path-count oracle only once.

The source permanent problem is #P-complete under polynomial-time metric reductions, by the many-one strengthening of [Valiant's theorem](https://www.sciencedirect.com/science/article/pii/0304397579900446) due to [Zankó](https://doi.org/10.1142/S0129054191000066). Composing its reduction with the one-query decoder above gives #P-hardness under that same notion. For membership in #P, a witness is a permutation of the vertices; accept exactly if every consecutive pair is an arc. Use fixed-length binary vertex names and reject out-of-range or repeated names to get one accepting witness per path.

The distinction is structural: finding a maximum return matching is easy, but counting the maximum-return words records an arbitrary permanent. The polynomial padding reads that count despite the requirement that every ordinary tournament path total is odd. No claim about realizing any prescribed odd total follows from this reduction.


## Bounded local reversal degree and the threshold problem

The hardness already holds when each outer vertex is incident to at most three reversed arcs. To see this without an extra counting theorem, replace each vertex of degree \(d\ge1\) in a bipartite input graph by \(d\) ports in its own bank and \(d-1\) internal vertices in the opposite bank. Together these form the alternating path
\[
 P_1-Q_1-P_2-\cdots-Q_{d-1}-P_d.
\]
Give each port exactly one of the old incident edges, linking the corresponding ports of neighboring gadgets. In a perfect matching, exactly one port per gadget is matched externally, because all \(d-1\) internal vertices must use distinct ports. Removing any prescribed port leaves two even paths, each with its unique perfect matching. Thus perfect matchings correspond bijectively to those of the original graph. Every new vertex has degree at most three, no new vertex is isolated, and the graph is still balanced (the side imbalance of each gadget is the side imbalance of its original vertex). Apply the same tournament encoding to this sparse graph. In particular, hardness does not require a large number of reversed arcs incident to any one vertex.

Also, deciding \(H(T)\ge K'\) for a binary integer threshold \(K'\) is in PP, and admits a many-one reduction from binary-permanent threshold on this restricted family. For a binary permanent threshold \(k\), use the same one-query construction and compare \(H(T)\) with \(\lceil (n!k-1/2)(n+1)^m\rceil\). The \(1/4\) error proves both directions. Membership in PP is immediate by comparison of a #P function with an explicitly given integer. The actual many-one reduction above does not use any assumption on which hardness notion is already known for binary-permanent threshold.
