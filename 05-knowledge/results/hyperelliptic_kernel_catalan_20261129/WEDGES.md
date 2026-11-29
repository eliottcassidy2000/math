# Hamilton path averages from paired edge orientations

**PROVED.** The same field trace that forgets a sign on each of the five inverse pairs partitions all 1,024 labeled five-vertex tournaments into 32 fibers. If the square-sum circuit mask has weight \(w\), the **exact average** number of Hamiltonian paths in its tournament fiber is
\[
                         (15+6w)/4 .
\]
There is a reason the dependence is linear. With this marking no Hamiltonian order on five vertices can use two full marked wedges. On every regular tournament of order \(n\equiv1\pmod4\), \(n\ge9\), pairing all outgoing arcs at every vertex necessarily introduces a strictly positive interaction between some two bits.

## The marking on five sites

On vertices \(i\in\mathbf Z/5\), orient \(i\to i+1,i+2\). Label these two arcs by the exponents \(+(-2)^i\) and \(-(-2)^i\) modulo 11, respectively. Each of the ten nonzero exponents occurs once. Their unsigned distances in cyclic order are \(1,2,4,3,5\), precisely the earlier Frobenius marking of the [square-sum circuit masks](../quintic_pollock_29_20261129/FIELD.md). A subset of exponents marks the arcs to reverse, giving every labeled tournament exactly once. Multiplication of exponents by \(-2\) rotates the pentagon. Inversion of roots exchanges the two choices leaving each initial vertex. This exchange is a symmetry of the ten labels. It cannot come from permuting the five vertices, since it commutes with rotation and the centralizer of a five-cycle on five vertices consists of rotations.

The coefficient of the field trace at pair \(i\) is \(x_i\), the parity of the two reversals there. On setting \(x_i=0\) these arcs remain both directed toward or both directed away from their center. On setting \(x_i=1\) they form a directed two-edge path through it. The five bits record exactly which marked wedges can be traversed by a Hamiltonian path. Each of the 32 admissible sign choices in a fiber has equal weight.

## The formula at every size

Take any baseline tournament on \(n\) labeled vertices. Mark any family of edge-disjoint two-edge wedges with both arcs originally directed out of their center (both directed in works as well). Prescribe the reversal parity \(x_i\in\{0,1\}\) on each marked wedge. Sample orientations uniformly in this fiber, including fair independent choices on unpaired edges. For a set \(S\) of marked wedges, let \(L(S)\) be their undirected union and \(a(S)\) its number of components containing edges. An empty union has \(a=0\). Then
\[
 \mathbb E[H\mid x]
 =2^{1-n}\!\sum_{S:\,L(S)\text{ a linear forest}}
        2^{a(S)}(n-2|S|)!\prod_{i\in S}(2x_i-1).
\]
A linear forest is a disjoint union of paths, with isolated vertices allowed. In particular the nonzero coefficients in these centered coordinates have a geometric support and are strictly positive.

For an ordered vertex permutation \(\pi\), let \(D(\pi)\) be the wedges both of whose edges it traverses. An entire wedge is usable just when its parity is one, in which case precisely one of its two orientations fits. Every other required edge costs an independent factor of one half. The probability that \(\pi\) is directed is therefore \(2^{1-n}\prod_{i\in D(\pi)}(2x_i)\). Expand each factor as \(1+(2x_i-1)\) and sum over permutations. A permutation uses every edge of \(L(S)\) exactly when it contains those edges consecutively on each component. Such permutations exist precisely for linear forests. Contracting the components leaves \(n-2|S|\) objects to order and two directions per nontrivial component. This proves the formula. The uncentered product also proves that switching any set of parity bits upward can only increase the conditional mean.

For five vertices each marked wedge has vertex set \(\{i,i+1,i+2\}\) and center \(i\). Two such sets either intersect in two points, giving four edges on four vertices, or intersect in one of their centers, giving degree three. Neither union is a linear forest. Only the empty and single terms survive:
\[
 \mathbb E[H\mid x]=\frac{120+12\sum_i(2x_i-1)}{16}=\frac{15+6w}{4}.
\]
Any marking partitioning all the edges of a five-tournament into one outgoing pair per vertex starts from the unique regular tournament up to isomorphism.

For regular \(n\equiv1\pmod4\), there are \(M=n(n-1)/4\) marked wedges in a full outgoing pairing. Each vertex is in \(3(n-1)/4\) wedges, once for each pair it centers and once for each arc entering it. For a chosen wedge, at most \(9(n-1)/4-2\) wedges meet its three vertices, since the chosen wedge is counted three times. Thus at least \((n-9)(n-1)/4+2\) wedges are disjoint from it when \(n\ge9\). Each such partner gives a nonzero quadratic coefficient, \(2^{1-n}4(n-4)!\). Hence the five-site linear mean fails for a specified structural reason at every larger eligible order, independently of how the outgoing edges were paired.

## What the lifts retain

The [elliptic height formula](MASKS.md) gives exactly \(r=6-w\) distinct heights above the same mask, so the average ordinary path count is also \((51-6r)/4\). The mean retains the weight and forgets the cyclic placement. Placement can still change the distribution. Among the 32 tournaments over an adjacent pair, two have 15 paths. Over a nonadjacent pair none have 15. The average in both cases is \(27/4\).

| Marked fiber | Ordinary Hamilton path counts and multiplicities |
|---|---|
| Zero, containing the order-32 necklace signature | 1 (10), 3 (10), 5 (10), 15 (2) |
| Full, the unique single-height signature | 9 (10), 11 (10), 13 (10), 15 (2) |

Their supports intersect only at 15. These are all 1,024 orientations of a **marked** five-site pentagon counted once each, so the distributions weight isomorphism classes according to their labeled representatives in the fiber. This differs from the earlier six-site construction fixing the core and reading the five bits on the new incident arcs. The same trace works in both constructions. [Reproduce the complete distribution](pentagon.py) · [Six-site comparison](../quintic_pollock_29_20261129/README.md)

## Exact gain two, and the first obstruction to making independent choices

**FINITE-EXACT on the full labeled cube.** Every one of the 80 upward edges of the five-bit signature cube lifts to a reversal of a single physical arc that increases the ordinary five-site Hamiltonian path count by exactly two. Each edge has 8 to 24 such lifts among its 64 possible physical lifts. In fact the starting count can always be chosen from \(\{3,11\}\). The complete list of minimum sets of starting counts that cover every request is
\[
 \{1,9\},\quad\{1,13\},\quad\{3,9\},\quad\{3,11\},\quad\{3,13\}.
\]
No singleton works. This concerns freely choosing a representative for the requested change.

Requiring the same representative when two routes meet makes a difference. A lifted square has one tournament at each of the four signatures, with one physical flip and a gain of two on each upward side. There are exactly **120** such squares: 100 have counts \((1,3,3,5)\) and 20 have counts \((11,13,13,15)\). No three-dimensional face admits a consistent lift. Indeed a cube would have two parallel squares whose starting counts differ by two, and the two allowed square starts are 1 and 11.

For completeness, every such lift is included by the coordinate search. Opposite edges of a signature square must change the same physical bit: going around the square returns to the original word, and the two signature coordinates correspond to disjoint pairs of physical bits. The same fact on each square forces all parallel edges of a cube to use the same bit. It is enough to try the two possible physical directions for each chosen signature direction at each lower corner. The [certificate](pentagon.py) counts Hamiltonian paths directly using the 120 permutations of the five vertices, and applies this face test to all 1,024 lower words.

There are also exactly ten inclusions of one root label that increase **three** quantities by two at once: the five-site path count, the six-site apex path count, and the elliptic height. Five have transitions \((3,41,28)\to(5,43,30)\), and five have \((9,41,28)\to(11,43,30)\). In the script's zero-based edge order, the latter case includes word 664 with bit 5 appended. These are two distinct tournament readouts of a single change of label, each reversing one physical arc in its own tournament. They give a local choice of exact integer gains and exhibit the obstruction to combining three independent choices in this particular five-site model.
