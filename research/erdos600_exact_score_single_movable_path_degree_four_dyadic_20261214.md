# Exact compact-lift score is hard on a single movable path

**Theorem.** Exact balanced unit resizing remains W[1]-hard in the number of fiber sizes even if the eligible graph is **one induced path**, the connected cap-one base is an outerplanar triangle cactus of maximum degree four, and all sizes are powers of two. There is a parsimonious reduction from multicolored \(k\)-Clique using at most \(k+4\) sizes. Unlike the [path-forest construction](https://github.com/eliottcassidy2000/math/blob/bfb0cee68a226c3a5c5592fdd44b6e412efef0ae/research/erdos600_exact_score_hardness_connected_degree_four_path_alphabet_20261214.md), no component of the eligible graph is a separate wire or balance reservoir. This concerns exact score, not the asymptotic Erdős #600 gap.

## Input registers and a path with both signs of guard

Use the [color-packed clique registers](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) with binary decisions \(s_j\in\{-1,1\}\) (select with \((1-s_j)/2\)). The equations are \(\sum_j a_{ij}s_j=T_i\), for \(1\le i\le d=k\), with nonnegative explicit polynomially bounded coefficients and a known solution sign sum \(Q\). There are \(M\ge1\) decisions. Put \(X=2\sum_i T_i+2Q\), changing signs of the targets and \(Q\) together, if needed, so \(X\ge0\). The unknown sign convention is changed accordingly.

As in the path-forest reduction, the \(j\)-th payload is a path with two endpoints of type 1 and \(2a_{ij}\) interior sites of register type \(i\), in a fixed order. Add three types, denoted \(S,P,N\) (sensor, positive pin, negative pin). Here a word of types specifies consecutive vertices, and \(W_j\) means the \(j\)-th entire payload. The **one** eligible path is the concatenation
\[
PPS\ W_1\ S P P S\ W_2\ S P P S\ \cdots\ W_M\ S P P S\ S N^{D-1},
\qquad D=X+4M+3 .
\]
For \(M=1\) there is no middle block: the word is \(PPS\,W_1\,SPPS\,S N^{D-1}\). The final \(S N^{D-1}\) is a sign ballast of length \(D\). There are \(4M+3\) guard vertices outside payloads before that ballast. Give the \(d+3\) types distinct sizes \(B^i\), \(1\le i\le d+3\), with \(B\ge4\) a sufficiently large power of two. Give each eligible edge a private completion page of immovable size one. This produces the stated connected degree-four base, by gluing triangles along the consecutive path vertices. Every base edge has exactly one page. Any balanced unit move preserves nonempty fibers and makes every lifted edge lie on one through \(b+1\) pages, where \(b\) was the old cap.

## Isolate the product check without cutting the movable path

For a type \(i\), let \(H_i(x)\) count the signs at neighbors of its vertices, with each oriented path edge counted once at its source type. The gain is
\[
\sum_i B^iH_i(x)+\sum_i H_i(x)+J(x), \qquad
J(x)=\sum_{uv \text{ on the path}} x_u x_v.
\]
The middle term comes from the private size-one pages. The target below specifies a signed digit for each type and a low residual. Choosing \(B\) greater than every possible absolute digit discrepancy enforces each separately by reducing modulo \(B\) and dividing repeatedly. This \(B\) can have polynomial bit length, since all symbolic digit coefficients are bounded by the explicitly listed path length and the target magnitudes.

1. Set \(H_P\) to the sum of the path degrees of the \(P\)-vertices, and \(H_N\) to minus the sum of the path degrees of the \(N\)-vertices. These are respectively the maximum and minimum possible. Thus all neighbors of a \(P\)-vertex are plus and all neighbors of an \(N\)-vertex are minus. Every guard before the ballast is a \(P\)-neighbor and every ballast vertex is an \(N\)-neighbor (there are at least two consecutive \(N\)'s). No payload endpoint is a neighbor of either pin type.
2. The two sensor sites at the guard–ballast junction contribute \(0\) each: their neighbors are a plus and a minus. Every other \(S\)-site touches one plus pin and one payload endpoint. Thus \(H_S=2M+\sum_{\text{payload endpoints}}x_v\). Set it to \(2M+2Q\). Since each boundary product uses one fixed plus, the sum of all guard-to-payload products is now exactly \(2Q\).
3. Every guard-only and ballast-only product is known, including the single negative transition product. Denote their signed sum by \(J_0\). Set the low digit to \(\sum_i h_i+J_0+2Q+L\), where \(h_i\) are the prescribed high digits and \(L\) is the total number of internal payload edges. Then the internal payload product sum equals \(L\), its maximum. So every payload carries a unanimous nonzero sign \(s_j\), and the sensor equality implies \(\sum_j s_j=Q\).
4. Finally set \(H_i=4T_i\) for register types \(i\ge2\), and \(H_1=4T_1+2Q+2M\). In a coherent payload each interior size station is read twice, and the two size-1-*type* endpoints are read once internally and once by their plus guard neighbors (their physical fiber size is \(B\), not one). Thus these digits impose the required equations \(\sum_j a_{ij}s_j=T_i\).

A logical solution sets all payload signs and all other signs as above. Its payload balance is \(X\), and the guard/ballast balance is \(4M+3-D=-X\). It therefore reaches the target and is balanced. Conversely the digit equalities force every listed sign outside the payloads and recover the logical solution through the register equations. This proves parsimony without treating cuts between consecutive payloads as disconnected components. For every fixed color bundling size \(h\), the same proof uses \(\lceil k/h\rceil+4\) physical sizes at the inherited \(f(k,h)N^{O(h)}\) output cost.

The [quarter-clock register atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/4879bfb6278f91c56bb04f01374e1a771fe73182/abstract-concepts/exact-score-path-endpoint-quarter-clock.md) warns that the endpoint correction is signed. Here it is measured rather than canceled by positional periodicity: a shift from plus to minus at the terminal junction is allowed and charged explicitly, and all payload boundary terms are read before requiring unanimous signs.
