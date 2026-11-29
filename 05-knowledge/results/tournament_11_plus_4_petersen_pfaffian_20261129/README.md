# The 11+4 split: six-vertex switches, the Petersen lift, and an eleven-vertex exterior

**PROVED** except where marked finite-exact. There is a literal 11+4 split on the 15 arcs of a labeled six-vertex tournament. Eleven signs encode its class under even cut reversals; four signs describe a position inside that class. The same tournament has 15 signed Pfaffian matching terms, naturally indexed by the 15 edges of the Petersen graph. Their two-sheet lift is always the dodecahedral graph. Thus this beautiful return geometry cannot by itself recover the Hamiltonian-path count.

The [follow-up on detecting arc changes](../pfaffian_pentagon_boundary_20261129/README.md) gives a five-arc decoder, an order-eleven realization on Paley triangles, and a necessary directed four-cycle for every one-arc unit crossing above midpoint 14.

## 1. Five spokes and ten leaf arcs

Label the vertices \(0,1,\ldots,5\). Write \(a_{ij}=+1\) if \(i\to j\), and \(a_{ji}=-a_{ij}\). A cut reversal replaces \(a_{ij}\) with \(s_i a_{ij}s_j\). Fix \(s_0=+1\), as simultaneous negation of all \(s_i\) has no effect. Set
\[
 h_i=a_{0i},\qquad t_{ij}=h_i a_{ij}h_j \quad(1\le i<j\le5),\qquad P=\prod_{i=1}^5h_i.
\]
The ten \(t_{ij}\) are the rooted triangle signs in a fixed sign convention. They survive all cuts. The one extra bit \(P\) changes under an odd cut and survives even cuts. Given \(t,P\), choose \(h_1,\ldots,h_4\) freely and recover \(h_5=P h_1 h_2 h_3 h_4\) and \(a_{ij}=h_i t_{ij}h_j\). This proves the exact split
\[
 15=\underbrace{10+1}_{\text{invariant bits}}+\underbrace{4}_{\text{independent switches}}.
\]
Every fiber has 16 distinct labeled tournaments. Full switching has 32, and forgetting \(P\) pairs up the 16-member sheets. Equivalently an even cut is a class of five labels with one parity equation. Relabeling is a different operation from switching.

## 2. Fifteen Pfaffian terms, now on Petersen edges

Each perfect matching of \(K_6\) uses a spoke \(0i\) and two disjoint pairs \(u,v\) on the other four labels. Conversely a pair of disjoint two-subsets \(u,v\) determines that matching. The ten two-subsets are the vertices of the Petersen graph, and the 15 matchings are its edges. Define \(\epsilon_{uv}\) to be the permutation sign of the word \((0,i,u_1,u_2,v_1,v_2)\), with the pairs internally increasing. The two pair blocks can be exchanged without changing the sign. The corresponding Pfaffian term, used as the sheet voltage on Petersen edge \(uv\), is
\[
 z_{uv}=\epsilon_{uv}\,h_i a_{u_1u_2}a_{v_1v_2}
       =P\,\epsilon_{uv}\,t_u t_v.
\]
Changing \(t_u\) is just relabeling the two sheets over Petersen vertex \(u\). In particular a leaf-arc flip toggles a three-edge Petersen star. Flipping one spoke instead toggles the three pairings of the other four labels, which form a matching of three Petersen edges. These are two genuinely different triple geometries. The extra bit \(P\) negates every voltage, changing the return of each odd cycle and preserving that of each even cycle.

**Explicit lift.** In the order
\[
 (12,34,15,23,45;\ 35,25,24,14,13)
\]
the base is the generalized Petersen graph \(G(5,2)\): outer step \(1\), inner step \(2\), five spokes. Take \(P=-1\) and gauge by reversing the sheets at indices \(1,2,3\) in zero-based numbering. The voltages become precisely those from reducing \(G(10,2)\) modulo 5: outer and inner steps exchange sheets on wraparound, and spokes preserve them. This proves the lift is \(G(10,2)\), the dodecahedral graph. An odd permutation of the five labels negates \(\epsilon\) up to the vertex gauges that sort the two-subsets. Hence \(P=+1\) gives the same abstract lift as \(P=-1\). The replay checks the edgewise certificate. This is an exact instance of the [return/exchange rule](../moore_two_sheet_returns_and_collatz_20261129/README.md), not a construction of a larger Moore graph.

The rooted invariant split carries more information than the lift. Even with all 11 bits fixed, one orbit contains path counts 1 and 45. So neither the abstract lift nor even its labeled voltages can be a complete statistic for Chan–Pak. For construction searches, use the signs to organize arc changes and the actual paths to calibrate them.

## 3. The constant term and its limits

For every even order \(n\), fix a switch class and its two parity halves. For any ordered permutation of the \(n\) vertices there is exactly one normalized cut that makes it a directed Hamiltonian path: the edge signs along that spanning path recursively determine the cut signs. In an even-order path the edges in positions \(1,3,5,\ldots,n-1\) form a perfect matching. Multiplying their constraints shows that the compatible cut's parity is the product of the original oriented signs along those paired edges. Interchanging the first two vertices of the word negates the product. Thus exactly half the permutations have a compatible even cut, and half odd. In each parity half,
\[
 \sum H = n!/2,\qquad \mathbb E H=n!/2^{n-1}.
\]
The averaging identity is not a statement that the two halves have the same high counts.

**FINITE-EXACT, order six.** The stronger equality of the two *multisets* does hold in this order. There are 1,024 normalized switching states. Relabeling and converse partition them into six orbits with sizes \(120,240,360,144,40,120\). For each representative a relabeling, possibly followed by converse, returns to its switch class via an odd cut. It consequently bijects the two parity sheets and preserves path counts. The replay verifies the six orbit certificates and evaluates only the six representative path profiles. For example, the profile containing 1 and 45 is
\[
 \{1^3,17^3,23^6,41^3,45\},
\]
where the exponents specify multiplicity. The union of all six profiles is
\[
 \{1,3,5,9,11,13,15,17,19,23,25,27,29,31,33,37,41,43,45\}.
\]
Thus 7 and 21 remain holes on this complete 15-arc board, along with some other holes. This proves no new global Chan–Pak exclusion. The equality of the two multisets is special, not an automatic consequence of the averaging argument: for eight vertices and mask 111547136 in lexicographic arc order (forward arc = one), two parity halves both sum to 20,160 but their maxima are 649 and 657.

## 4. Literal 11+4 vertices in order 15

There is also an 11+4 cut construction that does not involve switching. Border the Paley seven-tournament to get a skew matrix \(C\) with \(C^2=-7I\), and double it as \(\begin{pmatrix}C&C+I\\ C-I&-C\end{pmatrix}\). Normalize the first row by diagonal signs and delete its point. The resulting order-15 tournament has signed matrix \(A\) with \(A A^\top=15I-J\). If \(B\) is the four-by-eleven cut matrix and \(D\) the internal four-by-four signed block, then
\[
 BB^\top=15I_4-J_4-DD^\top.
\]
Since \(\|D\|_2\le3\), this Gram matrix is positive definite with smallest eigenvalue at least 2. Thus four anchors supply four linearly independent tests on the exterior. In this concrete doubled tournament, **630 out of 1,365** anchor quartets distinguish all eleven exterior vertices by their four-bit profiles. For the other quartets there are one, two, or three duplicate pairs in 210, 210, or 315 cases, respectively; no profile occurs three times. These counts are exact for this construction, not assumed universal.

## 5. What transfers from the torsion split

[Shimada's complex elliptic K3 classification](https://arxiv.org/abs/math/0505140) excludes exactly \(C_9,C_{10},C_{12},C_2\times C_8\) among the 15 rational torsion types. This is a compatibility split, not a formula for rank records. In [PPVW §8.3](https://math.mit.edu/~poonen/papers/bounded-ranks.pdf), a family with height exponent \(1/d_T\) has heuristic upper threshold \(1+\lfloor24/d_T\rfloor\) for ranks occurring infinitely often, giving **2**, not 1, in the four exceptional rows. It is not a pointwise bound or a theorem about doubling records. There is an especially sharp contrast at the three original threshold-3 rows: Shimada Theorem 2.2 forces the reducible-fiber root lattices to be respectively 3A₆, 2A₇+A₃+A₁, and 3A₅+3A₁ for C₇, C₈, and C₂×C₆. Each has rank 18, so Shioda–Tate gives geometric Mordell–Weil rank zero on those complex K3 fibrations themselves (18 fiber classes plus the two section/fiber directions exhaust rank 20). A higher rank after base change or specialization is a different statistic. [Jaswal's \(C_2\times C_4\) family](https://manvirjaswal.github.io/papers/z2z4-rank-6/) gives infinitely many rank-at-least-six curves, above the original threshold 5.

One precise common tool is skew matrix structure, but it also marks the limit of the analogy. PPVW model varying corank in an ensemble of integral alternating matrices. Tournament sign matrices are constrained to \(\pm1\) off the diagonal: at even order the Pfaffian is a sum of an odd number of odd terms, hence never zero. At odd order an even principal minor gives the maximal possible rank \(n-1\). So rank itself is frozen in the tournament ensemble; *signed terms and the information lost by switching* are the useful arithmetic comparison. The 15 supersingular prime labels can name the five points and ten connectors, but no canonical prime-to-connector map is claimed.

Run `python3 replay.py` and `python3 boundary.py`.
