# An order-19 projective symmetry forces exactly 27 internal orbit cycles

Assume the conditional degree-57 Moore graph with a projective PG(3,7) maximum coclique, and a stabilizing element g of order 19. Its point/line action fixes one point and no line, as in the [projective stabilizer inventory](https://github.com/eliottcassidy2000/math/blob/be7ece965e0a794bd197a65303481d6e9bf62fe9/research/gauss-moore-pg3-stabilizer-five-cyclic-possibilities.md). There are 150 exterior line orbits, of length 19 each. Exactly 27 induce 19-cycles and the other 123 induce empty graphs. Moreover, each of the nine unsigned steps of g occurs in exactly three of these cycles.

An induced orbit graph is a Cayley graph on the cyclic group of order 19. If two distinct unsigned generators occur, the walks of increments a,b,−a,−b form a simple square, impossible in the Moore graph. Thus a line orbit is empty or a single cycle with one unsigned step. The point orbits contain no edges, and g preserves the point-line partition. For an unsigned step i let q_i count its line cycles. The mixed trace tr(A g^i) is 19 q_i.

The trace of g^i on either rational adjacency eigenspace is independent of i≠0 mod 19: its representation is a direct sum of trivial modules and copies of the 18-dimensional cyclotomic module, which has trace −1 at every nonidentity element. In particular all q_i are the same q. Write t_+,t_- for those traces. Since g^i fixes exactly one vertex, they sum to zero, and

    19 q = 57 + 7t_+ − 8t_- = 57 + 15t_+.

Consequently q≡3 mod 15. The disjoint step inventories satisfy 9q≤150, so q≤16. Thus q=3 and the total number of cyclic line orbits is 27. Also t_+=t_-=0.

The normalized exterior orbit quotient adjacency has spectrum 49^1, (−1)^21, 7^70, (−8)^58. To verify it, let N be the point-line incidence with line indices as rows. Then NᵀN=56I+J, so on g-invariant vectors N maps the 21-dimensional constant-orthogonal point space injectively to exterior −1 directions by the Moore point-line block equation. The constant exterior direction has eigenvalue 49. On the remaining 128 directions, the Moore polynomial gives 7 and −8. The quotient trace is twice the 27 cyclic orbits, namely 54, so 49−21+7a−8(128−a)=54 gives a=70. These are necessary constraints on a cyclic voltage assembly. They do not establish that the automorphism or graph exists.
