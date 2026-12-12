# The full Paley(27) rank-two shell and a Pfaffian coloring

For any doubly regular order, form the graph on labeled doubly regular skew sign matrices, joining boards whose difference has real rank two. **The graph is bipartite. Any two distinct neighbors of one board have difference rank exactly four.** For Paley(27), the full shell has minimum source-arc distance **30**, compared with **36** for its transposition-only portion. Precisely 4,212 pairs achieve 30, each a transposition paired with a mixed-sign trade.

## General skew-plane statements

Work in a fixed oriented orthonormal basis of the space perpendicular to the all-ones vector. A doubly regular board S determines a skew orthogonal complex structure J=S/sqrt(n) there. Its Pfaffian is +1 or −1. A rank-two neighbor reverses J on one invariant real two-plane and leaves it unchanged on the perpendicular space, by the [rank-two trade classification](https://github.com/eliottcassidy2000/math/commit/6309b7658c5b5d37093f057bf4ce4c7c80ed7564). This reverses the Pfaffian sign. Two distinct neighbors therefore have the same sign as each other, cannot differ in rank two, and differ by a nonzero skew difference of rank at most four. This proves both assertions, including orders where rank-two trades are not transpositions.

The spacing also has a complex-line interpretation. Write the two neighbors as S−2SP and S−2SQ, with P,Q orthogonal projections onto their invariant real two-planes. Then their source Hamming distance is n tr_R((P−Q)^2)/2 = 2n(1−t), where t is the squared complex overlap of the two lines. This uses the rescaling by 2 of the sign difference to obtain a ternary flip matrix, each unordered arc counted twice in the squared Frobenius norm. Equivalently t is the number of common flipped arcs divided by n. Orthogonal lines have disjoint flip supports and always close a rank-two square, with opposite corner S−2SP−2SQ. Positivity of both common flip signs relative to S is essential to that implication.

## Paley(27) replay

Use the [three-type classification and census](https://github.com/eliottcassidy2000/math/commit/607e26697332f7923a69e74c43ba1e474e9d9e6d). Types T, A, M denote the 351 transpositions, 39 all-positive affine switches, and 702 mixed-sign switches respectively. Here are the unordered-pair counts by type (distance: count):

- T–T: 36:2457, 40:6318, 46:7371, 52:27378, 54:17901.
- T–A: 36:1053, 48:6318, 54:6318.
- T–M: 30:4212, 36:10530, 48:122148, 54:109512.
- A–A: 48:351, 54:390.
- A–M: 36:702, 40:2106, 46:2106, 48:4212, 52:14742, 54:3510.
- M–M: 36:4914, 40:13689, 46:27378, 48:43173, 52:123201, 54:33696.

The finite replay constructs one flip mask per classified neighbor: for T, flip the swapped arc and both comparisons to each outside vertex where the two signs disagree; for A and M, enumerate the directed eligible triples as in the cited replay and insert the nine crossing arcs between each pair of banks. Use bit j(j−1)/2+i for i<j. The masks are distinct (1,092), with 27 set bits each. Loop over unordered pairs of masks; the popcount of XOR gives each table entry. This also recovers the [closed transposition-only formula](https://github.com/eliottcassidy2000/math/commit/82c0c576c34946b12fc9289c36cdd17510388848). The mixed lane has two separate affine-square orbits, each of size 351. The same split persists after adjoining Frobenius: to reproduce, replace each support's endpoints by x↦a x^(3^j)+b for each square a≠0, each b and j=0,1,2, then collect sorted edge sets. The one orbit in lane A has size 39; the one in lane T has size 351.

There is a structural explanation for the minimum across T–M. The overlap with a swap can only use arcs incident to the swapped labels. The trade has degree six on its banks. Thus overlap is at most twelve; reaching it requires both labels in the same bank (different banks share an arc, so can have at most eleven). In one bank their six external signs disagree exactly when they have opposite marks, by the signed-cycle rule. Then each of the twelve arcs is indeed shared. Each M has one negative and two positives in all three banks, hence six nearest T; each T has twelve nearest M by affine-square symmetry. This explains all 4,212 minimum pairs. The exclusion of a still closer A–A, A–M, or M–M pair uses the exact finite table.

These counts concern marked source arcs. They do not give a universal Hamming isometry for four-port compression, and the Paley(27) census is not being extrapolated to general prime powers.
