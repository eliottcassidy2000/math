# Thirty local tournament vertices for the thirty Petersen darts

The [Petersen dart prime test](https://github.com/eliottcassidy2000/math/blob/3c4aa5df7b4eb3c6a9a0f3ca061727e841e034d0/research/dedekind_a5_petersen_dart_sparse_prime_knots.md) has prime weights $30,2,0$ for split, double-transposition, and other unramified primes. Its positive zeta identity and prime-knot density are unchanged below. We reduce its tournament realization to **30 vertices**, with exactly one arc switch per involution bit, and prove optimality in that local model. An unrestricted class lookup instead needs only nine vertices.

## Fifteen switches

For an unoriented Petersen edge, ask whether Frobenius fixes both endpoints individually. This is not the ordinary edge-fixed bit: a Frobenius element may reverse the edge. A yes fixes both opposite darts, so the dart weight is twice the sum of the 15 bits. The split class turns on all 15. Each individual involution fixes exactly one edge pointwise: its two nontrivial orbits on the five letters are the two duads. As the involution varies, it gives every possible singleton bit. Other classes turn on none.

Start with the transitive tournament on 30 vertices, ordered in five blocks of six. In each block pair positions $(1,4),(2,5),(3,6)$. Assign the 15 switches to the 15 unoriented edges in any fixed order. For a yes bit reverse the corresponding arc; leave every other arc as in the transitive tournament. The switch arcs form a matching. A reversed arc from position $i+3$ to $i$ creates exactly the two cyclic triples obtained by inserting a vertex strictly between its endpoints. There is no cyclic triple with vertices outside that span, or with two reversed arcs, as two sides of a triangle always meet. Therefore the unmarked cycle count is **twice the number of yes bits**, for every Boolean input, not only the realized Frobenius inputs.

The construction is an ordinary tournament read after ordering the 15 sensors; it does not require an action of $A_5$ by ordinary tournament automorphisms. Nor does it reduce the number of fixed-dart predicates that an arithmetic implementation may have to evaluate.

## Sharpness with one distinct arc per bit

Suppose a fixed tournament is used at all-zero input and each bit independently flips its own distinct arc. As the zero input must have no directed triangles, the base is transitive. In a transitive order an arc spanning $d$ steps contributes exactly $d-1$ cyclic triples when flipped alone. Each singleton is an actual Frobenius input with weight two, so every assigned arc must span exactly three steps.

Two distinct length-three arcs can meet only as consecutive steps $i,i+3,i+6$. With both flipped, those three vertices make an extra directed triangle: it is not included in the singleton counts, because the long side was not flipped. No singleton triangle is lost when switching additional length-three arcs; the other two sides of such a triangle are shorter than three. Hence at the all-one split input the cyclic triangle count is 30 plus the number of these consecutive pairs. The required weight 30 forces the arcs to form a matching. Fifteen disjoint arcs require 30 vertices. Thus sharpness holds even though arithmetic supplies only the empty, singleton and all-one inputs, rather than the full Boolean cube.

More generally, for $m$ independent bits each worth $b\ge1$ cycles in this one-arc protocol, if empty, singleton and all-one inputs are required, the minimum is the first $n$ for which the distance-$(b+1)$ graph of the linear order has a matching of size $m$. Its components are paths in residue classes modulo $b+1$; the exact capacity is the sum of the floors of half their orders.

## Unrestricted class lookup

If one may branch globally on Frobenius order, nine vertices suffice: use the regular cyclic tournament on nine vertices at a split prime, two cyclic triples in a block order at an involution prime, and a transitive tournament otherwise (pad with ordered singleton vertices as needed). Nine is then minimal: a tournament on $n$ vertices has $\binom n3-\sum_v\binom{d^+(v)}2$ directed triangles, and for eight vertices the minimum of the outdegree sum occurs with four degrees three and four degrees four, giving at most 20 cycles. A smaller tournament can be padded without changing its cycle count. The regular nine-vertex tournament realizes 30. The two optima thus answer different encoding questions.

The same local protocol compresses the [degree-20 oriented-triangle read](https://github.com/eliottcassidy2000/translations/commit/6c6cbe1869197bcba595d7832d76382cb55b32b0) by merging opposite orientations to ten Boolean sensors: the first $n$ with ten matching arcs of distance three is 21. This is a triangle-count read; it does not preserve the other construction's Hamilton-path statistic.
