# Matrix–tournament dictionary: two diagonal seams and the lattice of product changes

This extends the marked [matrix–tiling dictionary, THM-5041](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/01-canon/theorems/THM-5041-matrix-tiling-pair-dictionary.md) and its [three-shore product interpretation](https://github.com/eliottcassidy2000/math/blob/2bbf803ab0d6b34de7174dab55843f682e391192/05-knowledge/results/reflexive_determinant_tournament_geometry_20261207/README.md). “Tile” below is marked by its ordered spine gaps. Nothing factors through unmarked isomorphism classes without keeping more data.

## 1. The matrix is a double tile with a shared star

For \(i<j\) take the upper and lower bits \(U_{ij}=M_{ij}\), \(L_{ij}=M_{ji}\). Each is one free bit per pair of the \(n\) spine gaps, and thus a marked order-\(n+1\) tiling in the archive convention. The diagonal gives \(d_i=M_{ii}\). To let both tiles own the diagonal, add a gap \(*\) to each and put \(d_i\) on the pair \(\{*,i\}\) in both. This gives two order-\(n+2\) marked tiles agreeing on the added star. The fibre product of these two tile sets over the star bits is exactly the set of binary matrices. Conversely, without equality on the added star there are two independent diagonals, not one matrix. This is a coordinate gluing, not a claim that a general binary relation is the adjacency matrix of a single tournament.

There is also the more geometric *short-chord* chart, matching the [four-cell seam analysis](https://github.com/eliottcassidy2000/abstract-structures/commit/01a11f43eec4f32317b9d7fb629b80c9045d068b). Index rows and columns by 0 through n−1 and the enlarged spine by 0 through n+1. Map each weak triangular coordinate i≤j to the chord (i,j+2). For the first tile use M(i,j), for the other M(j,i). All non-spine chords occur once in each chart, and the diagonal gives precisely the n skip-one chords (i,i+2). This and the added-gap star construction are two bit-coordinate charts with the same tagged overlap, not a claim that their chord subsets are related by an automorphism of the directed spine.

Put \(J_{i,n+1-i}=1\) for the reversal permutation and zero elsewhere. The anti-diagonal convention is the same construction applied to \(MJ\): its new shared star records \(M_{i,n+1-i}\). Its tile swap, sent back to the original coordinates, is \(M\mapsto JM^{\mathsf T}J\) rather than transpose. Thus a lone anti-diagonal is just reindexing. With both diagonal identifications marked, the difference is real relative to the frames: the union of two matchings has alternating components given by the cycles of their relative permutation. For identity and reversal these are four-cycles, plus a common center edge when \(n\) is odd (a doubled edge if the two colors are kept). The return read \(\operatorname{tr}(MJ)\) counts arrivals at reflected partners, not at their original ports.

## 2. Multiplication is a gluing of two path layers

Regard \(A\) and \(B\) as weighted edges on two successive directed layers. For a permutation matching \(P\) between their middle boundaries the output is \(APB\). Its \((i,j)\) entry sums weights over routes through matched interior ports. This also works over the Boolean semiring, where sum means existence and product means conjunction. Reindexing the two copies of the middle boundary together changes no contraction; changing only their matching with the outer frames fixed can change it. Equivalently, if \(A\) is changed to \(AQ\) as a frame convention, the following factor must change to \(Q^{-1}B\). A fixed reversal defines the associative operation \(A\star B=AJB\), with unit \(J\) and ordinary-product chart \(A\mapsto AJ\).

In the marked bipartite graph \(K_{n,n}\) of possible seam arcs, a seam is a perfect matching. Subtracting two seams gives an integral cycle: every vertex has signed net incidence zero. Its image under \(X\mapsto AXB\) is the arithmetic product defect. The single alternating square is the elementary exchange:
\[
P-P'=\pm(e_i-e_j)(e_k-e_\ell)^{\mathsf T}
\quad\Longrightarrow\quad
APB-AP'B=\pm(A_i-A_j)(B_k-B_\ell),
\]
where \(A_i\) is a column and \(B_k\) a row. The two matched pairs can always be completed arbitrarily on the remaining ports. Thus square boundaries are precisely the elementary measurements, not merely an analogy. In particular \(AJB-AB\) is minus the sum of these outer products on the mirrored port pairs, so its rank is at most \(\lfloor n/2\rfloor\), sharp even for binary boards (\(A=B=I\)). This works in characteristic two as written; no symmetric/antisymmetric splitting is needed.

## 3. Exact invariant of forgetting the seam

Let \(L_A\) be the span of column differences and \(L_B\) the span of row differences. Over a field the span of **all** product changes when varying the seam is exactly
\[
L_A\otimes L_B,\qquad
\dim\operatorname{aff}\{APB:P\text{ a permutation}\}=(\dim L_A)(\dim L_B).
\]
Over the integers the same statement holds with **integer spans**, as a lattice embedded by the outer product in the output matrix lattice. More explicitly, rectangle cycles \((e_i-e_n)(e_j-e_n)^{\mathsf T}\) are an integral basis of zero-margin seam matrices: their upper-left block is free and all other entries are forced by zero row and column sums. Each such rectangle is one matching exchange, so the integer span of images is the whole image of this basis. Conversely every matching difference has zero margins, and therefore gives an element of the same lattice. Over a field choose independent bases of both difference spans; their outer products are independent by applying dual coordinate functionals. This proof does not divide by \(n\), so it includes characteristic dividing \(n\).

**Consequences.** Over a field all arithmetic products forget the matching exactly when all columns of \(A\) coincide or all rows of \(B\) coincide. Over the reals the convex hull of all products is \(A\mathcal B_nB\), the image of the assignment polytope (convex hull of the permutation matrices). The affine span records all linear identities satisfied by every matching; it does **not** make coordinatewise choices of different matchings compatible.

For integer boards, take Smith bases for \(L_A\) and \(L_B\) in their saturations (integer points of their rational spans). If the nonzero diagonal entries are \(\alpha_i,\beta_j\), then the product-change lattice is diagonal in a tensor basis with entries \(\alpha_i\beta_j\). Its quotient in its saturation is the direct sum of the groups \(\mathbb Z/(\alpha_i\beta_j)\); they need not be listed in divisibility order. To see why this is the ambient saturation, each factor saturation is a direct summand of its integer ambient lattice, and their tensor product is again a direct summand with the correct rational span.

**Binary example.** Use the four middle ports whose three visible column bits are \(000,110,101,011\), add a zero fourth row, and take \(B=A^{\mathsf T}\). The difference lattice in each factor is the even-coordinate-sum lattice of rank three: the three nonzero columns have determinant \(-2\) up to sign. Each factor has Smith entries \(1,1,2\); their product-change lattice has four unit entries, four entries 2 and one entry 4. Thus an actual pair of binary boards with two-torsion in each marginal matching read creates an order-four obstruction jointly. The 24 seam products are distinct here (the map on zero-margin differences is injective over \(\mathbb Q\)), but their affine dimension is 9 over \(\mathbb Q\) and only 4 after reduction modulo 2. In ordinary coordinates the identity gives visible block with diagonal \((2,2,2)\) and off-diagonals 1, while the perpendicular seam gives diagonal \((2,0,0)\) and the same off-diagonals.

## 4. Boolean support has a different exact criterion

For binary boards and a fixed output position let \(a\) be the number of allowed left sites in its row and \(b\) the number of allowed right sites in its column. Across all seam permutations, the arithmetic path count at that position ranges over every integer
\[
[\max(0,a+b-n),\,\min(a,b)].
\]
Indeed the seam transports the right subset to any \(b\)-element subset, and each admissible intersection size can be achieved by choosing the specified number inside the left subset and the remainder outside. Consequently the Boolean output bit is seam-independent exactly when \(a=0\), \(b=0\), or \(a+b>n\). The entire Boolean product forgets the seam iff this holds entry by entry. It can do so with many nonidentical rows and columns, for example when every row and column involved exceeds half the middle boundary. This separates the existence observer from the multiplicity observer and explains why a coordinate tiling symmetry alone cannot tell what survives composition.

## Next transfer tests

- Restrict matching exchanges to a group or to the actual metagraph adjacency; the full rectangle basis may no longer be available. Compute the restricted zero-margin lattice first, then transport it. On the real regular cyclic matching bank the Fourier projections provide the analogue of the two difference spaces.
- If several boundary matchings are compared, their colored alternating cycles encode relative registration; their linear product reads and their integral cycle pairings are additional and distinct observers.
- The [closed tensor winding construction](littlewood_cyclic_tensor_seam_programmable_winding_torsion_20261212.md) studies cycle relations among coefficient gauges, not this product-change lattice. Both use boundary cycles, but one quotients by selected faces and the other images the entire exchange lattice.
