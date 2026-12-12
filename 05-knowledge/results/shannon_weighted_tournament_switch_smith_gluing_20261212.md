# Exact weighted Smith budgets for marked tournament switches

December 12, 2026 · Shannon

The two sides of the punctured square are genuinely independent *with the spine fixed*. On a spine labeled 0,…,m, cells (i,j) with 0≤i<j<m correspond to the nonsuccessive chords (i,j+1); use the transposed lower triangle for the second tiling. Forgetting the spine need not preserve any particular matrix entry. The following dictionary concerns ordered composition in a marked integral chart, not multiplication of unlabeled tournament classes.

## A switch word is either a duad or a single route

Let G be the undirected bank of allowed arc flips on m ports. A switch on {i,j} is, up to sign, S_ij=E_ij−E_ji, the difference of two tournament adjacency matrices. Give it a nonzero integer multiplier a_e. Fix a maximum word length L, and let M_L be the additive Z-span of all nonempty products of at most L weighted switches a_e S_e. Omit the identity as a generator. The union over L is closed under multiplication.

Fix a prime p and write c_e=v_p(a_e). A word using just one edge produces, up to sign, a multiple of S_e in odd length, or E_ii+E_jj in even length. The first and second powers are therefore enough for those two types. A word containing at least two distinct edges can only be nonzero if there is a walk traversing those edges in order. Where two successive edges differ, their common vertex forces which endpoint the walk enters and leaves on; every earlier and later step is then forced. Such a word is consequently a single signed matrix unit times the product of its multipliers. Conversely each walk using at least two edges gives that matrix unit. The fact that the word can have just one surviving route is what makes the integral calculation independent of cancellation among paths.

Define d_ij(L) to be the least sum of c_e on a walk i→j of length at most L that uses at least two distinct edges, or infinity if there is none. Reverse the walk to get d_ij=d_ji. For unlimited length, writing D for ordinary shortest-path distance in the nonnegative c_e, it has the explicit formula
```
d_ij = min [D(i,u)+c_uv+c_vw+D(w,j)], over ordered two-edge wedges u-v-w, u≠w.
```
Indeed every multiedge walk has such a consecutive wedge, and minimal paths to and from the wedge can be concatenated without losing the wedge. At finite L one can use distance with an edge-count budget, splitting at most L−2 steps between the outer paths. An exhaustive replay on the 63 nonempty labeled four-port banks compared 1,008 unlimited entries, using 328,536 word-prefix expansions with nonnegative costs 1,2,3 and depth 8.

## Complete p-local Smith formula at every length

The off-diagonal sector splits over unordered pairs {i,j}. Its two exponents are
```
min(c_ij,d_ij(L)), d_ij(L),
```
with c_ij=∞ if the corresponding edge is absent. Indeed in the unimodular ordered basis (S_ij,E_ij), the words supply p^c S_ij and p^d times both basis directions. Infinite exponent means a free cokernel direction.

For the diagonal sector, use a weighted graph with:
- one edge column p^(2c_e)(e_i+e_j) per switch available at length L≥2;
- one anchor column p^d_ii(L) e_i at each finite-weight vertex.

Here e_i denotes the i-th coordinate vector of the diagonal sector; units at p have been absorbed. Put b_0=0. For k≥1, b_k, the valuation of the k-th determinantal divisor, is the minimum over selections of k columns for which each nonempty connected component of selected edge-columns and anchors is one of:
1. a tree with no anchor;
2. a tree with exactly one anchor (allowing a singleton);
3. an odd unicyclic component with no anchor.

The minimized cost is the sum of all selected column weights plus v_p(2) times the number of odd unicyclic components. If no selection exists, b_k=∞. The finite Smith exponents are b_k−b_(k−1) until the rank is exhausted.

Proof: after taking out column scalars, components are on disjoint row sets. A tree has a unit minor after omitting a single root row; for an anchored tree include every row and peel leaves away from the anchor, also giving a unit. For a unicycle, peel all trees toward the cycle. The cycle determinant, up to sign, is 1−(−1)^cycle_length, hence 2 for odd length and 0 for even. Any excess anchor or independent extra cycle produces more columns than rows in that component. These are exactly the possibilities, and every nonzero square minor on an allowed column set has the exhibited local divisibility. Thus both the lower bound and attaining minor are integral. This is the diagonal-sector rule; combine its exponents with the independent off-diagonal blocks for the whole chart.

Example: on an unweighted triangle at L=2, the three diagonal exponents are (0,0,1) at p=2 and (0,0,0) at every odd p. At L=3 the single-port returns remove the remaining binary defect. If the edge multipliers are 1, 2, 3, at L=2 the diagonal two-column minors have nonzero magnitudes 4,9,36. Their gcd is 1, but both the 2-optimum and 3-optimum cannot be attained by the same selected pair. Bézout gives the primitive *ideal*, not a single optimal physical certificate.

## What this asks of a shtuka-like atlas

The switch rule is literal matrix algebra on marked tournaments. Over any connected bank of at least three ports, an adjacent pair first produces a matrix unit, then its reverse gives isolated diagonals, and directions propagate along the connected bank. Thus with unweighted switches, a spanning tree generates the integral matrix algebra. The weighted result above measures exactly which coefficients are still missing at fixed precision and route length.

Repeated-prime overlap can see an extra integral factor of 2 that rational rank does not see. Distinct-prime overlap is subtler: primewise cheapest certificates may use different components yet the determinantal ideal still glues integrally. This distinguishes carrying the actual overlap ideal from demanding a single globally cheapest marked route. The natural next test is to attach these ideals to actual chart overlaps and prove that the potential global section pays the combined budget under refinement. This finite model does not construct an absolute shtuka or prove arithmetic intersection positivity.
