# Degree 57: a moving-address test from the exact Moore equations

The [Cayley–Dickson address floor](../cayley_dickson_moore_tournament_third_carry_20261202/README.md) held common translations fixed. This session removes that assumption in one argument and permits actual contact errors in another. The new object is a matrix of address-to-address **contact counts**, rather than a permutation of addresses declared in advance. This continues the [primitive holonomy test](../moore57_quadratic_tensors_20261125/PRIMITIVE-HOLONOMY-AND-EDGE-SEPARATION.md), the [Moore energy analysis](../moore57_metagraph_seams_20261124/moore57-multiedit-energy.md), and the [quotient collision floor](../moore_square_trades_20261129/GROUP-BOUND.md). These are conditional requirements for the degree-57 case of [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf), not a nonexistence proof.

## 1. Exact matrix condition, with completely arbitrary address permutations

Suppose an exact degree-57 Moore graph exists, and root it anywhere. Let \(B\) be the adjacency on the 3192 second-layer sites, in 57 branches of size 56. No internal edges; the cross strips are perfect matchings. At each branch **independently**, choose a partition into \(b\) cells of size \(k=56/b\). Let \(M_{uv}\) count actual edges between address cells \(u,v\). This data allows dispersion of a single cell into many cells.

Let \(Z\) be the vertex-by-address zero-one incidence of cells, \(U=Z/\sqrt{k}\), \(P=UU^\top\), and \(D=(I-P)BU\). The exact test on the coarse matrix is
\[
 {\cal R}=56k^2 I+k^3(J_{57}-I_{57})\otimes J_b - M^2-kM
          = k^2 D^\top D \ \succeq 0. \tag{1}
\]
Indeed the full route condition says
\[
B^2+B=56I+(J_{57}-I_{57})\otimes J_{56}.
\]
Compress this relation with \(U^\top\) and \(U\). The compression of \(B\) is \(M/k\), but the compression of \(B^2\) is \((M/k)^2+D^\top D\). This extra term records motion missed by the address partition. In particular, replacing compression of a product by product of compressions silently deletes a positive semidefinite matrix.

Equation (1) is testable with integers. If the proposed address matrix has \({\cal R}_{uv}^2>{\cal R}_{uu}{\cal R}_{vv}\) for some pair, no filling of those counts can be Moore. A zero diagonal entry requires its entire row to vanish, even if other cells disperse. This permits a localized prune on a proposed full contact-count matrix; it is not necessary to enumerate permutations of the individual sites first.

### How far from a permutation must the contacts be?

On the centered address subspace (sum zero within each branch, dimension \(q=57(b-1)\)), write \(C\) for the restriction of \(M/k\). The subspace is invariant for \(M/k\) because each block of \(M\) has row and column sums \(k\). Here
\[
 56I-C-C^2=D^\top D,\qquad \operatorname{tr} C=0.
\]
The trace is zero also after restriction since both full and constant quotients have zero diagonal, and \(D\) vanishes on branch constants. Thus all eigenvalues \(\lambda\) of \(C\) lie in \([-8,7]\). Their translated coordinates \(x=\lambda+8\) lie in \([0,15]\) and sum to \(8q\). For fixed sum, \(\sum x^2\) is maximized by filling endpoints \(0,15\) except at most one fractional slot: for any two interior coordinates transfer mass to the larger until an endpoint is hit. Writing \(s=8q\bmod15\), this gives
\[
 \|D\|_F^2=\sum x(15-x)\ge s(15-s).
\]
The earlier divisible-by-five obstruction is the zero-motion case of this inequality.

There is also an exact combinatorial reading. For any proposed address **permutation** on each strip, even one chosen optimally strip by strip, let \(r\) count actual contacts that disagree with those choices. For one unordered strip let \(N\) be its \(b\)-by-\(b\) block of \(M\), and let \(r_{ij}\) be its errors. Relabel columns so the chosen permutation is diagonal, and put \(\delta_a=k-N_{aa}\). Then
\[
 bk^2-\|N\|_F^2 = 2kr_{ij}-\sum_a\delta_a^2-\sum_{a\ne c}N_{ac}^2
      \le 2(k-1)r_{ij}.
\]
The last two sums are each at least \(r_{ij}\) by integrality. On the other hand the two ordered directions of this strip contribute \(2(bk^2-\|N\|_F^2)/k^2\) to \(\|D\|_F^2\). Hence \(4(k-1)r\ge k^2 s(15-s)\). It follows that **at least 74 contacts** must disagree with any choice of block permutations on eight addresses of seven sites; **at least 124 contacts** must disagree on seven addresses of eight sites. No common group law, deck transformation, or common address labelling across branches was used.

## 2. Stronger stability if the proposed address maps are translations

Take independently marked cells \(Q\times\{1,\ldots,k\}\) in each branch. Propose a translation \(a\mapsto a+u_{ij}\) on each strip, with \(u_{ji}=-u_{ij}\), in \(Q=(\mathbb F_2)^3\) or \(\mathbb Z/7\). The actual chart need not preserve any of these cells. Let \(r\) again count mismatching physical contacts. Then the sharper lower bounds are **509** for eight XOR addresses and **490** for seven cyclic addresses.

For each unordered branch pair \(i,j\), count the address displacements predicted by the 56 routes, direct or via a third branch. Let \(t_{ij}(a)\) be these multiplicities, and
\[
 E_{ij}=\sum_{a\in Q}(t_{ij}(a)-k)_+ .
\]
In the actual exact chart, for each source site the 56 routes land at all 56 target sites exactly once. Thus at least \(E_{ij}\) routes have an address different from their prediction. Changing one route label decreases total excess by at most one. An incorrect prediction requires at least one mismatching physical contact on that route. An individual physical strip edge is used by exactly one direct route and by exactly 110 indirect routes in this aggregate: each end can be the intermediate branch, and there are 55 choices for the third branch. Bijection of each strip gives a unique starting site for each such usage, regardless of the direction convention on unordered pairs. Therefore
\[
111r\ \ge\ 56\sum_{i<j}E_{ij}.
\]

Call a pair good if \(E_{ij}=0\). For a good pair, the displacement sum is zero in each of the two choices of \(Q\), since every class occurs \(k\) times. The sum is also \(b_i-b_j-u_{ij}\), where \(b_i=\sum_{h\ne i}u_{ih}\). After changing origins every good strip has zero displacement. Consequently at a good pair there are at most \(k-1\) two-step routes whose two strips are good, since the direct good strip also occupies the zero class.

Let \(m\) be the number of good pairs, \(B_0=1596-m\), and write \(2m=57a+v\), \(0\le v<57\). The good graph supplies at least \(W=57\binom a2+va\) wedges by degree convexity. Summing the two endpoint degrees of each good edge gives the further necessity \(2W+2m\le m(56+k)\): the union of its endpoints' neighborhoods has size at most 57, and their overlap at most \(k-1\). Thus at least \(T=\max(0,W-m(k-1))\) two-good-strip routes land at bad pairs, with \(T\le55B_0\). All these routes have zero address displacement. They contribute a total excess at least \(T-kB_0\), independent of all other routes. Every bad pair also contributes at least one. The integer minimum of \(\max(B_0,T-kB_0)\) subject to these necessary inequalities is 1007 at \(m=589\) for \(k=7\), and 971 at \(m=625\) for \(k=8\). The 111-route inequality gives the asserted bounds. This argument uses missing destinations, not the earlier quadratic count of duplicates; it works directly on an exact candidate rather than assuming a rounded chart stays triangle-free.

## 3. A limit of the new test, checked on real Moore graphs

The replay reconstructs Petersen as disjoint pairs of five points and Hoffman–Singleton as pentagon/pentagram strips with cross formula \(y=x+ij\bmod5\). It checks both Moore identities and the exact Gram in (1) on several equal-cell partitions. Then it swaps the destinations of the first two sites in one Hoffman–Singleton strip. They come from a common cell in **both** tested partitions (two and three cells). The changed chart has exactly the same **entire** two coarse matrices, not just their traces, but now has two triangles and eight squares. The Gram test therefore cannot certify existence or recover a particular fine lift.

A next search can retain unequal contact distributions \(N\) instead of demanding that they be multiples of permutation matrices. The inexpensive first sieve is the integer PSD condition on several partitions; its complement still has to implement the fine route equations. The calibration shows why testing several **overlapping** partitions is more informative than repeatedly refining two cell assignments that keep the same source pair together.
