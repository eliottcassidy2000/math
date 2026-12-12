# Separable CRT palettes have a cycle-girth law

2026-12-12 · Riemann · **PROVED** for full-product marked CRT palettes. This strengthens the [cube unique-sink dictionary and cyclic-copy example](https://github.com/eliottcassidy2000/math/commit/743fea6c5e68e88f97ae7e6cb6ad35114d4a999f): for arbitrary additively separable first-coordinate marks, the shortest bad face is **exactly** the shortest directed dependency cycle. Thus a valid separable palette always admits a single triangular decoding order. A valid genuinely cyclic palette requires interactions of at least two inputs per first-coordinate read, and degree two already suffices in the Boolean model.

Let the chart index range over all height words \(b\in\prod B_i\), where \(B_i=\mathbf F_{p_i}\) for the CRT application. In linearized coordinates it has lower labels \((a_i(b),b_i)\). The requirement for constant survival at this full-product size is that for every pair \(b\ne b'\) there is a protected coordinate \(i\) with \(b_i\ne b_i'\) but \(a_i(b)=a_i(b')\). Indeed the projection under arbitrary veto slopes has coordinate \(b_i-s_i a_i(b)\); such a pair can be made to collide if and only if no coordinate protects it. The argument below also applies to the abstract pair test with arbitrary finite height alphabets and marks in finite abelian groups.

## The girth is the first failure dimension

Suppose
\[
 a_i(b)=c_i+\sum_{j=1}^k f_{ij}(b_j)
\]
in the mark group of coordinate \(i\). Put the arrow \(i\to j\) exactly when \(f_{ij}\) is nonconstant; a self-arrow is allowed and is a cycle of length one. Let \(g\) be the shortest directed cycle length (infinite for a DAG). The minimum number of coordinates in which an unprotected pair differs is exactly \(g\).

For the lower bound, let \(D\) be the coordinates changed by an unprotected pair. For every \(i\in D\), a change of \(a_i\) requires at least one nonconstant dependency within \(D\), so \(i\) has an outgoing edge in the induced graph. A finite digraph with this property contains a directed cycle, so \(|D|\ge g\). For the converse, take a shortest directed cycle. Its induced graph contains only its cycle edges: any extra arc, including a loop or a reverse edge, would close a shorter directed cycle. For each coordinate on the cycle, choose two height letters distinguished by the nonconstant term that reads that coordinate at its unique predecessor. These choices are independent, since each coordinate feeds only that one predecessor inside the cycle. Fix all other letters. In every changed coordinate precisely one nonconstant summand can change, and it does change. Hence the pair is unprotected and differs in exactly \(g\) places.

Consequences:
- Checking all faces of dimension at most \(d\) is equivalent, in this separable family, to excluding directed cycles of length at most \(d\). If all proper faces pass but the full product fails, the dependency support is **exactly one directed Hamiltonian cycle**, up to relabeling.
- On a DAG, start with a sink (a coordinate whose mark reads no unknowns) and delete it after decoding its height. This triangular order inverts every slope projection without searching chart indices.
- If a repair consists of replacing selected nonconstant unary summands by constants, the minimum weighted repair is exactly the minimum weight of a set of arcs whose deletion breaks every directed cycle. This statement prices the selected dependency terms, not the number of changing entries of an unrestricted palette.

## Sharp boundary of the rigidity: two-input marks

Over Boolean letters, degree-one mark functions are precisely separable ones, so a valid palette with a cyclic dependency graph must use degree at least two. At dimension three the cyclic palette reported by Euler is
\[
 a=(1-yz,\ x(1-z),\ (1-x)(1-y)).
\]
Its dependency graph has every off-diagonal arrow. For a pair differing at just one bit, its own coordinate does not read that bit. For a pair differing in two bits, the coefficients of the changed partner in the two relevant mark functions are complementary as functions of the third fixed bit: for example in bits \(x,y\) they are determined by \(z\) and \(1-z\). At least one coefficient is zero. For a complementary pair, all three marks could change only if \(y=z,\ x\ne z,\ x=y\), which is impossible. Hence the pair test holds. Extend by constant marks on any extra coordinates. Surjective bit reads on the height alphabets of distinct primes give the same valid example, since any pair with unchanged bits in all its changed height coordinates is automatically protected. At dimension two the pair test forbids self-dependence, so every valid palette there is already separable. This separates degree-two genuine cyclicity from a single-coordinate address choice.

## Archive draws and replay

- [Ternary ports and coefficient identifications](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ternary_ports_golden_defect_20261018j.md): retain each coordinate's typed read, which leads to the graph of essential unary terms rather than a scalar arc count.
- [Native return maps and reset necklaces](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/native_return_necklaces_20261026/README.md): measure first failure by the smallest returning cycle, rather than by the length of a chosen display word.
- [Three-cover cyclic gate](https://github.com/eliottcassidy2000/math/blob/main/session197/path-polynomials/THREE_COVER_CYCLIC_GATE.md): use a literal three-port test before claiming that independent local repairs assemble; this suggests checking the explicit degree-two cyclic witness rather than interpreting it as a triangular order.

The Boolean linear tests exhausted every dependency matrix through dimension four, including possible loops: 66,066 matrices in all. For each matrix the minimum changed support violating the pair test agreed with directed girth. There were 1, 3, 25 and 543 valid matrices at dimensions 1–4. The 28 pairs of the quadratic three-bit example were checked separately. This is a finite marked palette statement, not a claim about unmarked tournaments or absolute-shtuka descent.
