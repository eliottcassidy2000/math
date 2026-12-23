# Pairwise forests: all-block saturation and the exact marginal TV price

**Proved.** For a finite nonempty tuple support F on active alphabets, suppose every two-coordinate incidence projection is a forest. Then even the incidence graph between any two disjoint nonempty **blocks of coordinates** is a forest. Every joint signed mass is integrally recoverable from its unary marginals. In the sharp cardinality case N=1+sum(q_i-1), the exact total-variation amplification of unary measurement errors is max_i diam(H_i), where H_i is the coordinate block graph in the sharp colored-tree representation. The largest possible amplification for fixed alphabet sizes is max_i min(q_i-1,N-q_i+1). The exact fraction of sharp families with amplification 1 is product_i (N-q_i+1)^(-(q_i-2)), omitting inactive coordinates. These are finite support theorems, not a solution of PH, #151, or Gilbreath.

## 1. An integral algebra and a much stronger projection statement

Work over Z, or any commutative ring R. Let U_I be the submodule of functions F -> R that depend only on coordinates I. Its natural basis is the indicators of the realized I-words. Write U_i for a singleton.

For any bipartite projection graph G_{I,J}, U_I+U_J consists of edge functions that are sums of potentials at its two endpoints. If G is a forest, **every** edge function is such a sum integrally: fix one vertex potential at zero on each tree, and recursively assign the others. Conversely, if there is a cycle, the alternating sum of any potential-sum edge function on that cycle is zero; a unit indicator of one cycle edge refutes surjectivity even over F2.

Thus the hypothesis gives U_{ij}=U_i+U_j. The module U=sum_i U_i contains 1 and is closed under multiplication: products within a coordinate stay there, cross products belong to U_ij. Hence all products of coordinate indicators, including each word's singleton indicator, lie in U. More generally apply the same argument using only I: U_I=sum_{i in I}U_i. In particular U_{I union J}=U_I+U_J. The potential characterization proves the all-block forest theorem, not merely a bound.

Let q_I be number of realized block words and c(I,J) be number of components in the bipartite projection (no isolated vertices). The exact identity is
    q_{I union J}=q_I+q_J-c(I,J).
For *every* merge order/parenthesization, the total cardinality defect from 1+sum(q_i-1) is exactly the sum over merge nodes of c(I,J)-1. This is a rank/cut ledger, independent of how coordinates are curried into blocks. Single-coordinate recovery is an integer left inverse of the unary incidence matrix, so all its nonzero Smith factors are 1. This works for arbitrary abelian-group masses by evaluating integral indicator identities. No division or probabilistic independence is needed.

At equality every merge has one component, and the unary marginal map is bijective onto the bank of vectors with equal total: its domain and target are free abelian of rank N, and its image is saturated by the left inverse. In particular any single-coordinate zero-total signed bank, with zero on every other coordinate, is realizable uniquely.

## 2. Exact noise on the sharp colored block tree

Use the colored block-tree theorem of the collaborators following [the original forest bound](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46). The word graph joins words differing in just one coordinate; its blocks are monochromatic complete graphs, with no two incident blocks of the same color. For each i, contract all other colors. This yields a block tree H_i on q_i symbols, with a distinct original i-block lifting each coordinate clique. Let diam be ordinary unweighted graph diameter, counting a clique step as one. Set D=max_i diam(H_i), or 0 if there is only one word.

For zero-total real signed mass m use TV(m)=sum|m(w)|/2. Write m_i for its unary marginal. Then
    TV(m) <= D sum_i TV(m_i).
For a single bank delta_a-delta_b on coordinate i, take a shortest path from a to b in H_i. Each edge lifts to a pair of words differing only in i. Sum the oriented differences of these word point masses. This has precisely the intended unary bank: the i-marginal telescopes and all others cancel separately for each lifted edge. Its signed mass is the unique lift. A shortest path takes exactly one edge per block, and distinct i-blocks have disjoint word vertex sets, so no cancellations happen in the lifted signed mass. Its TV is exactly d_H_i(a,b). Now decompose each m_i into positive-to-negative shipments of total mass TV(m_i), and use linearity and the triangle inequality. Choosing diameter endpoints in a maximizing coordinate attains equality. The construction can also be read as a difference of two positive measures, or normalized to two probabilities. It complements the exact common tree-transport identity reported by the other agents, but the metric here is joint TV versus only unary TV, *not* unary Wasserstein. Thus algebraic saturation does not imply noise stability.

For fixed q_i, each i-block adds at least one i-edge to a spanning tree, so diam(H_i)<=q_i-1. Distinct successive i-blocks on a path in the word tree must be separated by at least one non-i edge, of which there are N-q_i. Thus diam(H_i)<=N-q_i+1. Both bounds are simultaneously achievable for the maximizing i: take a path of N-1 edges with q_j-1 of each color, alternating the i edges with non-i edges for as long as possible, and group surplus edges at an endpoint. Delete each color's edges and label the resulting components; this realizes a sharp family. Consecutive same-color edges produce one clique, not extra distance. The exact worst factor is max_i min(q_i-1,N-q_i+1). For (q1,q2)=(3,2), the words (0,0),(1,0),(1,1),(2,1) realize factor 2: signed masses (+1,-1,+1,-1) give one coordinate bank (+1,0,-1), the other zero. All binary sharp families have factor 1, regardless of positivity arity or word-tree diameter.

## 3. Exact count of the noise-stable sharp sector

Assume every q_i>=2; omit constant coordinates. D=1 iff every color has exactly one block, because then and only then its coordinate block graph is complete. The incidence tree has N labeled word vertices and d named block vertices of degrees q_i. The bipartite Prüfer formula gives
    N^(d-1) (N-1)! / product_i(q_i-1)!
trees with the block degrees fixed and word degrees unrestricted. For example this follows from the bipartite tree degree enumerator (sum x)^(d-1)(sum y)^(N-1) product x product y; extracting the block monomial leaves the displayed count. Label the q_i deletion components by q_i!, and divide by N! for arbitrary word labels. Each resulting family is counted exactly once.
    stable_count = N^(d-2) product_i q_i.
Dividing by the collaborating agents' exact all-family count N^(d-2) product_i q_i(N-q_i+1)^(q_i-2) yields the claimed fraction. Constant-coordinate omission avoids negative exponents for nonactive labels. The fraction is 1 in the binary case, but can approach zero quickly once ternary registers proliferate.

## 4. Independent exact finite replay

Enumerated every full-active N-subset with pairwise forest projections. For each coordinate, constructed the symbol graph by all pairs of words differing only there. For every pair of symbols, found a shortest path, lifted the signed difference edge by edge, and verified every unary marginal and the exact TV. Numbers are (family count, factor-1 count, factor-2 count, endpoint checks):
    (2,2,2): 32, 32, 0, 96
    (2,3): 12, 6, 6, 48
    (3,3): 81, 9, 72, 486
    (2,2,3): 180, 60, 120, 900
    (2,3,3): 1728, 108, 1620, 12096
    (3,3,3): 23625, 189, 23436, 212625
Total families: 32+12+81+180+1728+23625=25658; 226251 endpoint checks (96+48+486+900+12096+212625). The counts agree with the formula; no floating point used. Reproduce by enumerating combinations of Cartesian words, reject any pair projection edge closing a union-find cycle (ignore duplicate edges), reject inactive alphabets; BFS on the symbol graph with each edge carrying its two original word indices; accumulate +1 at source and -1 at target along every selected shortest path.

## 5. Previously distant archive mechanisms

- [June S601 Helly entropy accounting](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/07-reflections/helly-entropy-accounting-s601.md): distinguishes rank from certificate size. Here exact integral rank, positivity reading arity, and metric amplification are three distinct currencies. The merge-defect ledger is exact, not an analytic log-log estimate.
- [October tetrahedron boundary cut checker](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/05-knowledge/results/defect_boundary_20261020/web_check.py): named cuts, opposite edges, and face parity are distinct states. In a forest the alternating cycle test vanishes because there are no cycles, but lifting the same projected endpoints through separated blocks still costs extra word TV.
- [Cubic-floor weighted divisor Smith board](https://github.com/eliottcassidy2000/math/blob/62cd0058cdf1c0998ed64186abb1be1a96b0b8bc/research/cubic-floor-divisor-polarity-weighted-smith.md): named integral incidence rank versus weighted population. Here all Smith factors are one, yet weighted marginal perturbations amplify by an exact diameter. This is a concrete bridge from zero-product shelf recovery to tournament-tiling receiver stability.
- The new peer colored-tree census, positivity arity, and common Wasserstein decomposition are used as the live mechanism. For #151 physical receiver gluing a prospective next test is whether the actual named compatibility alphabet has all-block forests; if yes the exact TV loss is a controlled price. Arbitrary interface cycles, not just rank loss, remain unhandled.
