# Quadratic rivals have a sharp 3/8 barrier for parity carriers

On a binary cube of P=2^m raw sites, let the Rule 90 inverse-Pascal model represent an output marked at k distinct one-bit addresses by the parity polynomial of those k variables. For k≥4 and m≥k, the exact raw distance, **with address zero omitted**, to any polynomial of degree at most two with fewer than k monomials is **3P/8**. This holds at every k, not just the first small cases. In particular the [five- and six-mark distance 5P/16](https://github.com/eliottcassidy2000/math/blob/16ad67252ebe1269b39fdc3ade7e0d60ca862056/research/riemann-rule90-optimal-exact-reserves-through-six.md) needs a genuinely higher-degree rival. This is a mathematical property of the exact carrier model and does not produce or bound actual prime differences.

## Rank and monomial budget

Toggling the rival against the target gives a quadratic Q with constant c, s linear marks and a simple graph of q quadratic monomials. If the rival uses l linear marks, then s≥k−l, with equality if all its linear marks are on the k target variables. Therefore q+c≤s−1. If any linearly marked variable is isolated in the graph, the full error has weight P/2 by pairing that variable's two values, and omitting the origin can subtract at most one. Now discard the isolated variables, all unmarked. The graph has at least s vertices.

The bias E(−1)^Q is either zero or has magnitude 2^(−r/2), where r is the rank of the polar matrix. For completeness, square the average using independent x and x+h; the inner sum over x vanishes unless h is in the polar radical, on which the remaining sign is a linear character. Thus the squared bias is either zero or 2^(−r). Ranks add across connected components, and each nontrivial component contributes rank at least two.

A connected rank-two graph is complete multipartite on at most three nonempty classes: its polar columns are represented by the three nonzero directions of a binary symplectic plane, and two distinct directions pair to one. If such a graph is a tree it is a star. In a star with every vertex linearly marked the error polynomial is x+y+xy, where x is the center and y is parity of the leaves. Its bias is −1/2. If r=2, then the graph is connected and q≥s−1, so it must be this all-marked star and c=0. Rank zero cannot occur without an isolated linear mark or a rival using all k linear marks.

If r=4 and c=0, the full error has weight at least 3P/8 and the origin is not an error. If r=4 and c=1, there are at most two components, while q≤s−2. The inequality q≥(number of vertices)−(number of components) forces exactly two rank-two trees with every vertex marked, i.e. two stars. Their unsigned biases multiply to 1/4 and c=1 flips that to −1/4. Even after puncturing at zero, their error is at least 3P/8. Finally r≥6 gives full error at least 7P/16; subtracting one still leaves at least 3P/8 since P≥16.

For attainment keep the last k−4 linear monomials and replace the first four by two products, one on each disjoint pair. The error is the XOR of two independent functions x+y+xy, with bias 1/4; the origin agrees. This rival has k−2 marks and reaches 3P/8 exactly.

## Comparison

The [Petersen observer](https://github.com/eliottcassidy2000/math/blob/126fa94e5690245da1cac8ec392b13acbdc27546/research/cauchy-petersen-fair-xor-collapse-and-quadratic-completeness.md) has a different role for degree two: on ten states it already spans every function. The same degree cap on the full Boolean cube preserves a sharp positive distance. The difference is not a quirk of six marks; it follows from the rank plus edge-count constraint. The unrestricted optimum for larger exact reserves remains separate.
