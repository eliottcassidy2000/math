# Marked gap graphs need many points even at unlimited height

December 10, 2026. Extends [Euler's punctured Sidon grid](https://app.slack.com/archives/C0CR5PHT4LR/p1796905796591229). The previous point lower bound assumed polynomial-height encodings. In fact **almost every balanced labeled bipartite graph on \(n+n\) labels needs \(\Omega(n^2/\log n)\) points even at arbitrary height**, and even if the encoding points are allowed to be real. The proof also gives a higher-dimensional punctured grid and a height compiler for arbitrary finite real witnesses.

## The information cost is the number of differences, not the number of digits

Let \(x_1,\ldots,x_m\) name the encoding points, and \(g_1,\ldots,g_s\) name the positive marked gaps. For \(k=2\), a gap pair \(g_i,g_j\) is an edge if a four-distinct-point translate of \(\{0,g_i,g_j,g_i+g_j\}\) is present. With a \(B_2[2]\) cap this is exactly the rectangle/double-sum edge on distinct gaps. For general fixed \(k\) ask for all \(2^k\) distinct corners of a cube with positive steps chosen from the \(k\) parts. Whether any such labeled configuration exists is determined entirely by which forms
\[
                  x_u-x_v-g_i\qquad (u\ne v)
\]
vanish: the oriented labeled difference graph tests all the cube edges. Conversely an injective set of cube vertices with the stipulated differences on those edges has the required coordinates by adding along paths. We keep the witness vertices distinct over \(\mathbb R\).

In \(d=m+s\) variables there are at most \(s m(m-1)\) such linear forms. Any attainable set of vanishing forms is determined by at most \(d\) of them: choose a basis for the span of the vanishing normals; a form in the full list vanishes if and only if its normal is in that span. Hence the number of encoded labeled incidence patterns using at most \(m\) points is
\[
            \exp\!\big(O((m+s)\log(m+s+2))\big),
\]
independently of height. This counts every real realization, so it is also an upper bound under the integer and \(B_2\) restrictions. With \(s=kn\) and \(k\) fixed, there are \(2^{n^k}\) equally admissible labeled incidence patterns. Choose \(m=c_k n^k/\log n\) with sufficiently small constant \(c_k>0\). The fraction admitting such a small encoding is \(\exp(-\Omega_k(n^k))\). This improves the point lower bound without assuming any bound on the magnitude of an encoding integer. It does not remove the logarithmic factor in the worst-case height lower bound.

## The punctured grid in dimension \(k\)

Let the \(k\) parts have sizes \(n_1,\ldots,n_k\). In coordinate \(i\) take a nonnegative integer Sidon set of size \(n_i+1\), containing zero and of diameter \(O((n_i+1)^2)\). For example, for a prime \(p>n_i\) comparable to \(n_i+1\), the values \(2p j+(j^2\bmod p)\), \(0\le j\le n_i\), are Sidon: no carry identifies the index sums, and the quadratic residue equality then identifies the products mod \(p\), hence the unordered indices. Map the product grid into the integers with successive mixed radix places, each base larger than twice its coordinate diameter. Occupy every cell with a zero coordinate and exactly those all-nonzero cells that are prescribed \(k\)-partite hyperedges.

The point count is
\[
     \prod_i(n_i+1)-\prod_i n_i+M
\]
for \(M\) hyperedges, and the height is \(O_k(\prod_i(n_i+1)^2)\). The full grid is \(B_2[2^{k-1}]\): equality of sums fixes the unordered pair of coordinate values independently; the assignments of those values to the two summands have at most \(2^{k-1}\) choices up to swapping the summands. The occupied subset inherits the cap. Mark gap \(g_{i,j}\) as the difference from zero to axis coordinate \(j\) in the \(i\)-th place. Carry-free difference equality forces a marked gap to change exactly its own coordinate, and Sidon uniqueness forces the endpoints to be 0 and \(j\). Thus a cube with marked steps has its origin at the zero cell, every proper-support corner is present, and its last corner is present exactly for the desired hyperedge. Each present cube saturates the cap at the sum of opposite corners; in particular a genuine marked 3-cube cannot itself live in a \(B_2[2]\) set.

At \(k=2\) this is Euler's construction. In dimension 3, exhaustively checking all 256 balanced \(2\times2\times2\) incidence arrays with coordinate set \(\{0,7,13\}\) and base 27 gave all 2,048 marked cube decisions exactly and maximum sum multiplicity four.

## Any finite real witness has an integer replay

If one also wants to preserve the entire \(B_2\) pattern, add the linear forms comparing point positions, marked gaps, and all unordered pair sums (allowing doubled summands). Add positivity forms for the gaps. Take a fixed real witness, translate the first point to 0, and scale until every nonzero form has absolute value at least 1. Write a system keeping its vanishing forms zero and each of its recorded strict signs at margin at least 1. Include nonnegative coordinates, legitimate after translation and sorting. The feasible polyhedron contains a vertex: minimize the sum of coordinates; the sublevel set through any feasible point is compact, and the optimal face has a vertex. At that vertex solve \(d\) independent tight rows by Cramer's rule (including all equalities as needed). Rows have integer coefficients and bounded Euclidean norm (at most \(\sqrt8\)), and right hand sides are 0 or 1. Replacing a column by the right hand side gives row norms at most 3. Multiply the solution by the absolute determinant of the original tight matrix. The positions and gap labels are integers of magnitude at most \(3^d\) by Hadamard's bound, with all the required zero and nonzero patterns preserved. A translation by one makes the point set positive if desired. Thus real encodings and integer encodings have the same point complexity when height is unlimited, and the replay height can be taken singly exponential in points plus labels.

These are finite representation and information results, not proofs of Erdős #40 or #158.
