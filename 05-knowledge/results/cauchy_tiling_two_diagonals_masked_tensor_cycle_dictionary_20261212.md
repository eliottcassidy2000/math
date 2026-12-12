# Two marked tournament tilings, two diagonals, and the topology of a matrix read

**Exact coordinate encoding and an invariant of the masked multiplication tensor.** The diagonal changes which two ports are identified; a reversal in the drawing is not a reversal of all tournament arcs.

## 1. Both identifications preserve the shared diagonal

Use the fixed spine $0\to1\to\cdots$ and read the free arc by its chosen orientation.

- On $n+1$ tournament vertices, the free arc $(i,j+1)$ for $0\le i<j<n$ labels the strict upper entry $(i,j)$. Use the same chart, transposed, for the strict lower half. The two parts are disjoint, and together encode exactly the non-reflexive entries.
- On $n+2$ tournament vertices, the free arc $(i,j+2)$ for $0\le i\le j<n$ labels the **weak** upper entry $(i,j)$. Transpose the second weak chart to obtain the weak lower half. They share exactly $n$ entries, the diagonal. A pair of marked tilings is a matrix precisely when the two readings on those overlap entries agree, coordinate by coordinate. A fraction $2^{-n}$ of the independent pairs satisfy the seam, leaving $2^{n^2}$ matrices.

This is a fiber product over the shared diagonal. It changes the **edit topology**: if we insist on one raw tile flip at a time and require agreement after every flip, there are $2^n$ connected components, one per fixed diagonal, each a cube on $n(n-1)$ off-diagonal bits. If we allow the two copies of a diagonal entry to flip synchronously, the connected edit graph is the ordinary matrix cube with those directions weighted two in raw flips. Equivalently, one permitted mismatch at a time suffices to walk between all agreed encodings. These are marked graphs, not ordinary tournament classes.

## 2. The perpendicular diagonal is a different contraction rule

Let $\pi$ be a permutation of the column labels, with matrix $P$ chosen so $(AP)_{ir}=A_{i,\pi(r)}$. The diagonal of $AP$ reads the matching $i\mapsto\pi(i)$ in the original square. Interpret the perpendicular diagonal as the anti-diagonal in the usual square drawing: its permutation is the reversal $J$.

If $X=AP$ and $Y=BP$, then
$$
(AB)P=X P^{-1}Y.
$$
Thus the right-reindexed chart carries the associative product $X\star_P Y=XP^{-1}Y$, with unit $P$. For the anti-diagonal, $J^{-1}=J$: insert the same reversal at the middle seam. If it is omitted, even original $A=B=I$ gives the wrong encoded result for nontrivial $J$. Under a ring endomorphism $\sigma$ fixing permutation entries, the semilinear analogue is $(A\sigma(B))P=X P^{-1}\sigma(Y)$. Equivariance of a common frame is real data, not implied by knowing both unmarked tiles. There is no claim here of a Frobenius that acts across all number-field places.

## 3. Keep both diagonals: a graph controls the multiplication tensor

Let $H$ be the bipartite graph of marked output positions between row ports and column ports. For any inner dimension $m\ge1$, the masked multiplication tensor is
$$
T_{H,m}=\sum_{(i,k)\in E(H)}\sum_{j=1}^m a_{ij}\otimes b_{jk}\otimes c_{ki}.
$$
Each term is a composable two-step path with its retained endpoint record. A connected component of $H$ uses its own first-factor rows, second-factor columns, and outputs, so $T_{H,m}$ is the direct sum of the tensors of these components. The shared middle index still has $m$ values in every summand.

For the union of two perfect matching reads, relabel columns so the first matching is the identity. The second becomes their **relative permutation**. Each cycle of length $s\ge2$ gives one alternating cycle $C_{2s}$ in $H$; each fixed point gives one shared edge, not two parallel edges. If the second diagonal is perpendicular, the relative permutation is the reversal: exactly $\lfloor n/2\rfloor$ four-cycles plus an isolated edge if $n$ is odd. The joint read therefore decomposes as $\lfloor n/2\rfloor$ full $2$-by-$m$ times $m$-by-$2$ tensors, plus one inner product if $n$ is odd. For ordinary square multiplication $m=n$. A cyclic shift instead gives one long alternating cycle, not a collection of squares.

This is not a quotient algebra: for $n\ge3$, $A=E_{12}$ is invisible to both the main and anti-diagonal reads, but $AE_{21}=E_{11}$ is visible on the main diagonal. At sizes at most two the two reads together see the whole matrix, so size three is the first possible failure for this read. Dropping input indices is not the same operation as masking the output.

## 4. The cycle type can be read without seeing the marked coordinate basis

**Invariant.** At fixed positive inner dimension $m$, for masks that are the union of two perfect matchings, the relative cycle type is determined by the tensor up to invertible changes of basis on its three factors preserving the output leg. Conversely that cycle type suffices for equivalence by relabeling.

For proof, contract the output leg against a coefficient array $C$ supported on $H$. Its bilinear slice is a direct sum of $m$ copies of $C$, one per middle index. Therefore its rank is $m\,\operatorname{rank}(C)$. Study the intrinsic locus of nonzero slices of rank $m$, taking its closure over an algebraic closure. In array coordinates this is the rank-one locus inside the support space of $H$. A rank-one array $uv^\mathsf T$ has support $\operatorname{supp}(u)\times\operatorname{supp}(v)$, a rectangle in $H$. It must be contained in one connected component. The irreducible pieces now have just three forms:

1. An isolated shared edge contributes a line.
2. A four-cycle contributes the single irreducible three-dimensional cone of rank-at-most-one $2$-square matrices.
3. A longer cycle has no complete $2$-by-$2$ rectangle. Its maximal rectangles are its two-edge stars. These give one two-dimensional linear piece per vertex. Two of the planes intersect along a line precisely when their stars meet along an edge. Their incidence graph is exactly the longer cycle.

The dimensions, linearity, and intersection dimensions are invariants under changing the output basis, and independent changes of bases on the two input factors preserve slice rank. This recovers the fixed points, two-cycles, and all long cycle lengths. Conversely draw the two masks in their alternating-cycle orders and relabel rows and columns. The argument works over every base field, including characteristic two; rank loci are taken geometrically to avoid statements about point counts over a small field. Exact control checked all 5,913 permutations of orders one through seven for the component/cycle identity. It is a geometry of the **matrix action tensor**, not merely a geometric visualization of a matrix.

## Archive marks and next test

- [Central Newton layer split](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/01-canon/theorems/THM-2412-delta-exponential-and-central-newton-layer-split.md): strict and weak halves do not have the same interface. Here equality on the *named shared entries* gives the exact matrix pullback, rather than merely an agreement in central-layer cardinality.
- [Mirror-pair metagraph](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/05-knowledge/results/marked_mirror_pair_metagraph_growth_20261204/README.md): pair marks can differ from ordinary tournament classes. Here the perpendicular diagonal induces actual reversal pairs, read intrinsically in the four-cycle components of a product tensor.
- [March staircase exploration](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/04-computation/staircase_surprises_s164c.py): a base-relative order is operative data. Here it governs which arcs stand for the same coordinate; the basis-free rank-locus result is a separate recovery argument, not an assumption of symmetries for the March statistics.

For the absolute-shtuka program the corresponding test is whether two framed local comparisons induce the same relative matching cycle graph **and** the same integral registration for the $XP^{-1}\sigma(Y)$ contraction. The former is a necessary finite shadow, not a sufficient descent theorem. A next step is to determine how much of a general union of three or more matching graphs this rank-locus method can still recover, and where distinct gluing data share a shadow.
