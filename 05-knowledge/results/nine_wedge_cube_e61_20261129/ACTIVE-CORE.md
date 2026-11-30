# A strong corner bounds affine cubes at every order

**PROVED.** Suppose a tournament carries \(k\ge1\) independently oriented physical arcs, each having gain two, with \(H(T^S)=h+2|S|\) at every corner. There is an induced subset that retains all \(k\) arcs and all \(2^k\) exact counts and has a strongly connected tournament at at least one corner. Its order \(m\) satisfies \(f(m)\le h+2k\), where \(f\) is the minimum Hamilton path count of a strong tournament. In particular, an inverse problem specifying a fixed cube of exact counts is decidable by searching finitely many orders. The one-arc case and its 157-vertex bound at exponent 61 were already known. [One-edge bounded decision](../chanpak_profinite_automata_20261122/BOUNDED-DECISION.md)

To see this, make each of the marked arcs bidirected and keep every other orientation. This is a semicomplete digraph: every pair has at least one directed arc. Its strongly connected components are totally ordered, with every cross arc forward. Both endpoints of each marked edge belong to one component. At every corner Hamiltonian orders concatenate across those components, so the total count factors as the product of their counts. Two independently moving arcs cannot occupy distinct components. Their mixed difference would then be a product of the two nonzero individual component differences and positive counts for the untouched components. The prescribed mixed difference is zero.

Consequently all marked arcs lie in one component \(C\), and all other components contribute a fixed odd factor dividing the gain two. That factor is one. Restricting to \(C\) preserves every corner count. In the bidirected union, \(C\) has a directed Hamiltonian cycle by the semicomplete version of Camion's theorem. Its order is at least three: an orientation choice on an isolated pair has zero gain. A directed cycle of length at least three never uses both directions of the same undirected edge. Orient each flexible arc of the cycle in its prescribed direction, and choose the remaining flexible arcs arbitrarily. The resulting corner on \(C\) is strongly connected. Busch's minimum now yields the claimed order bound. [Semicomplete Hamiltonicity, Theorem 1](https://doi.org/10.1002/jgt.22888) · [Busch's strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf)

The same argument works for affine cubes with arbitrary nonzero signed gains. All moving arcs still lie in one component. The common exterior factor then divides the odd part of the gcd of the gains. Any such factor must be included when recovering the absolute counts. In particular gcd a power of two gives exactly the same strong-corner reduction.

For a three-cube containing the crossing at \(E_{61}=2^{60}(2^{61}-1)\), its largest corner is at most \(E_{61}+5\). The exact values \(f(157)=5^{52}\) and \(f(158)=9\cdot5^{51}\) bracket that bound. Any such cube can therefore be chosen on at most **157** vertices. For this particular target the two endpoints already require at least 39 vertices. Thus the reduced cube is confined to the same orders 39 through 157 as the isolated crossing. [Inherited crossing order interval](../chanpak_arc_fiber_grammar_20261122/README.md) For a cube of arbitrary starting height, \(f(11)=225\) already shows \(h\ge219\).

## A bound from the count table alone, including nonlinear corrections

**PROVED.** Let \(F:\{0,1\}^k\to\mathbf Z_{>0}\) be any prescribed table of ordinary path counts. Assume each coordinate changes some entry, and that the gcd of all entries is one. Form a graph on the coordinates by joining \(i,j\) if, on at least one parallel two-face, its four entries satisfy
\[
                     F_{00}F_{11}\ne F_{10}F_{01}.
\]
If the graph has \(c\) connected components and \(M=\max F\), then every tournament realization by physical arcs reduces to one with
\[
                     n\le c+\lfloor3\log_5 M\rfloor .
\]
If \(c=1\), the reduction has a strongly connected corner. This gives a finite realizability test for a proposed nonlinear correction table before any implementing tournament is known.

Indeed all across-component two-faces of the bidirected union have zero multiplicative determinant by ordinal factorization. Each component of the coordinate graph is confined to one union component, so the number of active union components is at most \(c\). A passive component contributes a constant factor to every entry. The gcd condition makes all passive factors one, and they may be dropped. No active component can have order two because its only arc would have zero effect at every corner. In each remaining component choose a strong corner by the Hamilton cycle argument. The choices concern disjoint arc sets and can be made simultaneously. If their orders are \(m_1,\ldots,m_d\), Busch's lower bound gives
\[
              M\ge \prod_j f(m_j)\ge 5^{(\sum_jm_j-d)/3}.
\]
This yields the claimed order bound. For an affine table with nonzero gains \(a_i,a_j\), its multiplicative determinant is \(-a_i a_j\) on every such face. Thus all moving coordinates certify membership in one component even when the ordinary additive mixed differences vanish.

## The two squares below 25 are the same at every order

**PROVED using the exhaustive small census.** At all tournament sizes, the initial heights \(h\le219\) of an additive gain-two square are exactly
\[
                     1,11,29,41,131,153,173,217 .
\]
Its largest corner is at most 223, strictly below \(f(11)=225\), so the active component has at most ten vertices. Add global sources to embed every smaller square in order ten. Reading the [ten-site receipt](cube_search_ten_receipt.txt) therefore gives the entire list, with no upper bound on the size of the tournament in the statement.

Only two such squares lie entirely below 25. Their heights are \((1,3,3,5)\) and \((11,13,13,15)\). The first has a unique four-site active core: take the transitive order \(0<1<2<3\) and reverse \(02,13\). The second has a unique five-site active core. Its lower upper-triangle word is `1100111111`, and its two physical arcs are \(13,24\). For the first, the maximal height 5 gives at most four active vertices by Busch; for the second, height 15 gives at most six. In the six-site census both eleven-path square records have respectively a common global source or global sink, yielding exactly the same five-site record on deletion. The five-site and padded four-site records are listed by `gentourng -q 5 | /tmp/nine-wedge-census 5`. All remaining components outside an active core carry one path and hence are individual vertices, totally ordered before or after it.

In particular, 14 is an even midpoint at which the square can close from either of two 13-path corners to the same 15-path corner. There is no square with two further independent gain-two continuations starting at that 13-path corner. On the lower side one obtains a different midpoint, 12, from the two exits of the common eleven-path bottom.

## Searching by the absolute count

**FINITE-EXACT, every tournament order.** No gain-two cube has starting count at most **2,047**. The two strong nine-site squares at \(2,047,2,049,2,049,2,051\) thus allow either first step over 2,048. No tournament of any size can furnish a third independent gain-two correction across that midpoint. In particular all such cubes are excluded around the perfect number 496 as well.

Every cube starting at most 2,047 has a strong corner on its active component and all corners at most 2,053. The unrestricted result through ten covers the small orders. At larger orders the entire strong inventory and the number of candidates with three single-arc gains of absolute value two remaining under the cap are as follows. Gains may have either sign because a strong corner can have any position in the cube.

| Active order | Strong classes with at most 2,053 paths | Classes with at least three candidate arcs | Signed cube incidences |
|---:|---:|---:|---:|
| 11 | 168,625 | 128 | 0 |
| 12 | 82,185 | 54 | 0 |
| 13 | 26,292 | 22 | 0 |
| 14 | 4,007 | 0 | 0 |
| 15 | 56 | 0 | 0 |

There are no eligible strong classes beyond 15. The hereditary cutoff follows both from the exhaustion of the extension search and from \(f(16)=3125\). The sum of the candidate column is just 204. The previous strong catalog through 625 gives the smaller benchmark 3,536 classes at order 11, 658 at 12 and one at 13. [THM-4744, complete strong inventories and interval chains](../../../01-canon/theorems/THM-4744-interval-chains-attain-busch-and-are-the-extremal-strong-tournaments-through-order-twelve.md) · [Full bounded-run receipt](cube_search_low_receipt.txt)

The [bounded search](cube_search_low.cpp) implements Moon's strong-vertex deletion theorem and Hamiltonian path insertion monotonicity. Starting from the unique strong triangle, attach a new vertex by all nonconstant contacts. Each extension is strong. Every strong class under the cap has a strong one-vertex deletion under the cap, so all classes are generated, and once a level is empty all later levels are empty. The quadratic endpoint formula in [the square census](CUBE.md) computes all contact counts; nauty identifies isomorphic extensions. After building a level, calculate neighbors of a strong corner from the same catalog, multiplying the counts of the neighbor's strongly connected components. A missing component or an excessive product lies above the cap. Test all combinations of three arcs whose individual gains are \(\pm2\), using the signed gains relative to this particular strong corner for every two- and three-arc count. It is essential to allow mixed signs because the strong corner can be at any level of its cube.

The integer arithmetic in the extension formula has a convenient bound. For a fixed partition of the old vertices into two marked sets, every ordered pair of directed paths on the two sets injects into the Hamiltonian orders of the old tournament. Repeatedly take the head of the path whose head beats the other head, then append any remaining tail. Consecutive entries in the merge are directed, and extracting the two subsequences recovers the input. Thus the total number of ordered path pairs taken over all marked subsets is at most \(2^n H(T)\). All positive contributions to any one linear or mixed coefficient of the endpoint formula are bounded by this total. Even at order 15 with input height 2,053 the intermediate sums lie within signed 32-bit arithmetic.

With nauty's headers and library installed, run the following commands from this directory. On platforms where the compiler already searches their locations, omit the include and library path flags.

```sh
c++ -O3 -std=c++17 -I/opt/homebrew/include -L/opt/homebrew/lib cube_search_low.cpp -lnauty -o /tmp/strong-wedge
/tmp/strong-wedge 2053
```
