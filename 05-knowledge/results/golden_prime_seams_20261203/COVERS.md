# Five addresses on a nonbipartite quotient

**PROVED for this construction.** Choose odd integers \(m,n\ge5\). At each site of the Cartesian product \(C_m\square C_n\) put a pentagon with addresses in \(\mathbb F_5\) and internal steps \(\pm1\). Between neighboring sites match each address to its image under
\[
 A(z)=2z\quad\text{east},\qquad B(z)=2z+1\quad\text{north}.
\]
Use the inverse permutation west or south. The matching edges alone form a five-sheet graph cover. Restoring the internal pentagons gives a 6-regular graph on \(5mn\) vertices. Every adjacent pair of pentagons induces a Petersen graph. In the address system of the first pentagon, the second pentagon uses steps \(\pm2\), and the matching joins equal addresses.

This uses the [affine transport test](../moore_recursive_tournament_encodings_20261130/README.md) and the [odd-loop orbit calculation](../moore_loop_insertion_tworegular_obstruction_20261203/README.md). The [Hoffman–Singleton construction](../collatz48_ogg_carries_hoffs_ten_20261130/README.md) supplies the bipartite control, with 100 rectangles in its ten-cell quotient.

## What survives composition

Every quotient square is elementary, since neither factor has cycles of length at most four. The compositions \(A\circ B=4z+2\) and \(B\circ A=4z+1\) differ by one. Comparing them around the square gives a nonzero translation, a five-cycle of addresses. Thus every square lifts along matching edges to one 20-cycle. Every odd simple quotient cycle of length \(L\) has return slope in \(\{2,3\}\), a product of an odd number of nonsquares. Its affine map has a unique fixed address and acts as a four-cycle on the other addresses. Its lift consists of an \(L\)-cycle and a \(4L\)-cycle.

The full graph has girth five. A triangle or square involving internal edges would either lie in one Petersen seam or project to a quotient triangle after suppressing the internal steps. A cycle of at most four using only matching edges projects without immediate reversal, because each bridge is a matching. The quotient has no triangles and its squares have fixed-point-free return maps. An internal pentagon attains the girth.

**FINITE-EXACT.** At \(m=n=5\) there are 125 vertices and 50 induced Petersen seams indexed by quotient edges. The 25 quotient squares all lift to length 20. Each of the ten quotient pentagons has lift lengths 5 and 20. Breadth-first search from each vertex gives diameter five and a radius-two ball of 37 vertices. A degree-57 Moore graph would require diameter two on 3,250 vertices. Under the additional equitable pentagon-partition hypothesis its 650-cell quotient would have parameters \((650,55,0,5)\), with five simultaneous transports between each nonadjacent cell pair. Our quotient has at most two common neighbors for a distinct pair. [Moore parameter calculation](../moore_recursive_tournament_encodings_20261130/README.md) · [Hoffman and Singleton's original paper](https://doi.org/10.1147/rd.45.0497)

## The golden eigenvalue and a unit defect survive further lifts

The 125-vertex graph is now a base of girth five. The concurrent [Petersen tower conservation theorem](../petersen_golden_seams_20261203/TOWER.md) therefore applies with arbitrary subsequent allowed offsets. In every one of our 25 cells the numbers of pentagons rooted at addresses 0 through 4 are exactly **32, 31, 31, 31, 32**. The finite check counts the edges in each radius-two outer layer, which are in bijection with the rooted pentagons by girth five. At the next order, 625, the sum over the five children of a root with count \(c\) is \(155+c\): the children each receive one fiber pentagon and five mixed pentagons per old neighbor, and the \(c\) old pentagons each select one child. Descending from address 0 and address 1 of the same cell thus gives totals that differ by **exactly one at every later depth**. The replay builds the full 625-site graph and checks the conservation equation above every root.

On the original Cartesian quotient, a nonconstant character along one pentagon coordinate and a constant along the other gives the adjacency eigenvalues \(2+2\cos(2\pi/5)=u\) and \(2+2\cos(4\pi/5)=u^{-1}\), for \(u=(3+\sqrt5)/2\). Copy the value at each parent to its five children. Every lift raises its adjacency eigenvalue by 2 and the degree by 2, so the Laplacian eigenvalue stays fixed. At the 125-site graph and after \(r\) further lifts the two adjacency values are \(u+2+2r\) and \(u^{-1}+2+2r\). This puts both the inherited golden phase and the unit integer defect in one explicit recursive family. The choice of initial roots is visible on the actual graph.

## The integer lost on a strip of four squares

In the displayed integer charts,
\[
 (A^k\circ B)(z)-(B\circ A^k)(z)=2^k-1.
\]
At widths one through four the exact differences are \(1,3,7,15\). The return permutation of the width-\(k\), height-one strip is the identity precisely when \(4\mid k\), since 2 has order four modulo five. On the five-by-five torus the width-four boundary is a simple quotient cycle of length ten. Each of its four constituent unit squares has nonzero translation, yet the boundary lifts to five disjoint ten-cycles. The exact defect 15 survives in the chosen integer charts after the permutation has forgotten it. This supplies a hostile control when extrapolating from the 100 individual Hoffman–Singleton rectangles. Exact integer defects depend on the chosen lifts; the cycle type is invariant under address relabeling.

For the augmentation character on the five addresses, \(\chi(g)=\#\operatorname{Fix}(g)-1\). Thus an elementary square gives \(-1\), a width-four strip gives \(+4\), and an odd closed walk gives zero. The graph realizes the same character values that distinguish the two sorts of Frobenius translations. To transfer a bound on a prime sum one still needs a correspondence with the actual Frobenius elements at each prime and a quantitative distribution theorem for primes.

## Exact cancellation over words in two based pentagons

**PROVED.** On the five-by-five quotient, the east pentagon based at the origin returns \(A^5=A\), and the north pentagon returns \(B^5=B\). These generate the full group of twenty affine maps: \(B\circ A^{-1}\) is translation by one, and \(A\) has order four. For a word of \(t\) such based pentagons, record the integer chart \(z\mapsto 2^tz+j\). Appending the east or north pentagon updates \(j\) to \(2j\) or \(2j+1\) at this **macro** scale. This is a chosen integral lift of the pentagon return maps on the five addresses. At the individual-edge scale their integer slopes would be 32. The macro records run once through every \(j\) from zero to \(2^t-1\).

For \(t=4k\), the slopes are one modulo five. Each translation occurs \((16^k-1)/5\) times, with one additional identity. Therefore
\[
\sum_{w\in\{A,B\}^{4k}}\chi(w)=4
\]
for every \(k\ge0\). In the very first block the intercepts range from 0 to 15; the unmatched terminal integer 15 wraps to address zero. For all other word lengths the affine slope differs from one and the total trace is zero. This gives exact five-color cancellation over an unrestricted word family with a known multiplicity for every address.

For \(t\equiv2\pmod4\), the return maps are involutions: \(\chi(g)=0\) and \(\chi(g^2)=4\). The simple east-north staircase repeated five times realizes this phenomenon on ten quotient edges: its action is \((B\circ A)^5=B\circ A\), with orbit sizes 1, 2 and 2. Its lift lengths are 10, 20 and 20. Uniform measure on the whole affine group gives mean \(\chi=0\) and mean \(\chi(g^2)=1\): the five involutions supply total 20, while the five translations' squared traces sum to zero. Using this finite identity for a weighted prime sum requires control of the distribution of the Frobenius elements in its arithmetic ordering.

### The Zeckendorf word constraint leaves a linear defect

**PROVED.** Exclude consecutive north letters, using a virtual east letter before the start. This is the language of fixed-length Zeckendorf representations with leading zeros. For \(t=4k\) there are \(F_{4k+2}\) words. Their graph trace satisfies the exact identity
\[
\sum_{\substack{|w|=4k\\w\text{ has no consecutive north letters}}}\chi(w)=3k+4.
\]
The physical address is still the intercept of the binary affine composition. The Zeckendorf integer represented by the word uses Fibonacci place weights. This theorem combines the admissible language with the graph transport; assigning that represented integer to a prime requires further arithmetic information.

**Proof.** Let \(h_{d,j}\) count words with previous bit \(d\in\{0,1\}\) and intercept \(j\in\mathbb F_5\). On appending a letter the transfer \(T\) sends both banks at \(j\) to bank zero at \(2j\), and also sends bank zero at \(j\) to bank one at \(2j+1\). Vectors constant within each bank form an invariant subspace because both address maps are permutations. Represent a class modulo that subspace by subtracting its own last entry from each row. Write
\[
 u=(1,0,0,0,0\mid0,0,0,0,0),\qquad
 v=(0,-1,0,0,0\mid0,0,-1,-1,0).
\]
Four applications of the displayed transfer give \(T^4u=u+v\) and \(T^4v=v\) in this quotient. Hence \(T^{4k}u=u+kv\). The trace functional \(5(h_{0,0}+h_{1,0})-\sum_{d,j}h_{d,j}\) kills the bank constants and takes values 4 and 3 on \(u\) and \(v\). This proves the identity. The error grows logarithmically in the number of admissible words. The verifier recomputes the two quotient identities with integer arithmetic.

## Which square arrays can encode a translation?

In the Hoffman–Singleton two-bank chart \(T_{ij}=ij\) over \(\mathbb F_5\), every rectangular mixed difference equals \((i-i')(j-j')\), up to the choice of orientation. This proves directly that all \(\binom52^2=100\) are nonzero. The table has a constant zero row. The [earlier order-55 and order-56 Latin boards](../moore_latin_chart_seams_and_repair_distance_20261128/README.md) instead encode physical endpoint and intermediate-branch permutations.

**PROVED.** If \(T\) is a Latin square of order five using symbols in \(\mathbb F_5\), at most 80 of its 100 mixed differences can be nonzero. Fix two rows. Their five columnwise differences omit zero, since each column is Latin, and sum to zero, since both rows are permutations. If there were only one equal pair, all four nonzero symbols would occur, with one repeated. Their sum would then be that extra nonzero symbol. Hence there are at least two equal pairs, each a zero mixed difference. Sum over ten row pairs. The bound is sharp. Row and column reordering alone normalizes any such square to first row and first column \(0,1,2,3,4\), preserving all zero-rectangle counts. In the exhaustive 56-square list the counts of zero rectangles are 20 (five arrays), 32 (fifty), and 100 (one).

**PROVED, necessary local condition.** For a hypothetical three-by-three magic square of distinct integer squares, write the entries as
\[
\begin{pmatrix}
e+p&e-p-q&e+q\\
e-p+q&e&e+p-q\\
e-q&e+p+q&e-p
\end{pmatrix}.
\]
This is the general centered form, using the two corner offsets and the line sums. Modulo five every entry belongs to \(\{0,1,4\}\). If the center is 1 or 4, only the zero displacement can give two square residues in opposite cells. Hence every entry equals the center modulo five. For center zero, \(p,q\in\{0,\pm1\}\); if both were nonzero, one of \(p+q,p-q\) would be \(\pm2\). Thus \(pq=0\) modulo five. Of the seven allowable residue charts, three are constant. Each of the four others has six nonzero mixed differences among its nine rectangles. Distinct integer roots can coincide after reduction. [Prior work on integer square assignments](../session143_magic_square_cyclic_bridges_20261103/SYNTHESIS_CHECKPOINT2.md)

Run `python3 -O verify_covers.py` here. It follows physical matching edges around every simple quotient cycle of lengths 4 and 5, checks the four strip boundaries, constructs every seam, and exhausts the Latin and magic residue charts.
