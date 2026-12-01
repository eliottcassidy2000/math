# One graph with odd girth 15 and 112 sites around its root

**CITED construction; PROVED counts below.** Take the additive group of residues modulo 113. Join two residues whose difference is in \(H=\{1,-1,15,-15\}\). This is the dense degree-four Gaussian interconnection network with modulus \(8+7i\). Its 113 sites form a Lee ball of radius seven; each vertex sees the other 112 in seven shells. Its shortest odd cycle has length 15. The graph also connects two earlier threads through exact cuts and a bijection to a finite-plane unit-distance ball. The classical network and the two-dimensional perfect Lee codes have primary constructions. [Martínez et al., *Dense Gaussian Networks*](https://doi.org/10.1007/s10766-006-0014-1) · [Golomb and Welch, *Perfect Codes in the Lee Metric and the Packing of Polyominoes*](https://doi.org/10.1137/0118025)

## Why the three numbers arise together

For any integer \(r\ge1\) put \(L=2r+1\), \(N=r^2+(r+1)^2=(L^2+1)/2\). The four-regular graph \(X_r=\operatorname{Cay}(\mathbb Z/N,\{\pm1,\pm L\})\) comes from the square grid by \((a,b)\mapsto a+Lb\bmod N\). Its period lattice has basis \((r+1,r),(-r,r+1)\). Both vectors map to zero, their determinant is \(N\), and the map is surjective. A period with coefficients \((m,n)\) has squared Euclidean length \(N(m^2+n^2)\). For \(m^2+n^2=1\) its Manhattan length is \(L\). For \(m^2+n^2\ge2\) its Euclidean length already exceeds \(L\), since \(2N=L^2+1\).

Hence the diamond \(|a|+|b|\le r\) has distinct images. Its \(1+2r(r+1)=N\) elements exhaust the vertices. Their distances from zero are exactly their Manhattan lengths. This also proves that \(N\) is the largest possible order of an abelian Cayley graph with two paired generators and diameter \(r\), since the same diamond must surject onto any such graph. The nonroot shells at \(r=7\) have sizes \(4,8,12,16,20,24,28\), summing to 112.

An odd closed walk lifts to a nonzero period because every closed walk in the infinite square grid has even length. The four shortest nonzero periods all have length \(L\); monotone step paths to them project to simple cycles. A repetition along such a path would require a nonzero period of smaller length or a monotone subwalk of zero displacement. From any root, these yield all \(4\binom{L}{r}\) shortest odd closed walks. The number of shortest unoriented odd cycles is therefore
\[
     \frac{2N}{L}\binom{L}{r}.
\]
At \(r=7\) there are **96,954** such cycles, or **193,908** primitive odd cycles of length 15 when the two directions are counted separately modulo cyclic rotation. The ordinary girth is four at this radius.

## Exact cost of making the graph bipartite

**PROVED.** Exactly \(L+1\) edges must be deleted from \(X_r\). Multiplication by \(L\) rotates the four steps because \(L^2=-1\bmod N\). Together with translations it acts transitively on edges. An automorphic image of one shortest odd cycle therefore uses each edge with probability \(L/(2N)\). Every bipartizing set must meet every such cycle, so has size at least \(\lceil 2N/L\rceil=L+1\). Color each representative \(0,\ldots,N-1\) by its parity. Exactly one edge of positive step 1 and \(L\) edges of positive step \(L\) wrap around the odd modulus. These are exactly the monochromatic edges. The fractional minimum odd-cycle-cover cost is \(2N/L\), attained by weight \(1/L\) per edge.

This gives the exact deletion count **16** at 113 vertices. At \(r=2\) it gives the previous Erdős #23 control \(C_{13}(1,5)\), including its deletion count of six without cut enumeration. At \(r=1\) the graph is \(K_5\). The proof at \(r=7\) sharpens a generic four-colorability statement: the graph is exactly 3-chromatic. Multiply labels by 56. The two absolute circular step sizes become 56 and 49. Three consecutive intervals of at most 38 residues are independent color classes, and the odd cycles preclude a two-coloring. [Earlier thirteen-site cut computation](../erdos23_session_synthesis_20261130/METRIC.md)

## A second ball from finite unit-distance graphs

The prior Hadwiger–Nelson archive records that the radius-two ball in the unit-distance graph of \(\mathbb F_{169}\), with the quadratic-extension norm over \(\mathbb F_{13}\), has 113 vertices and admits a five-coloring. Write \(C=\{z:z\bar z=1\}\), the 14-element norm-one group. The ball is \(C\cup(C+C)\), where zero is included in the second summand. For nonzero \(s=z+w\), the product \(zw=s/\bar s\) recovers the unordered pair from its sum. Only the seven antipodal pairs collide; all seven give zero. Thus \(|C+C|=\binom{15}{2}-7+1=99\). An intersection of \(C\) with \(C+C\) would give \(t^2+t+1=0\) for the ratio of the two summands. In characteristic 13 this would require order three in a group of order 14. Therefore the ball consists of the root, 14 neighbors and 98 sites at distance two. [Archived finite-plane computation, §10](../logic_lenses_jc2_collatz_hn_20261012.md)

The two balls have an explicit bijection. Choose representatives of the seven antipodal pairs of \(C\) and number them. Addition of the seven signed directions sends the radius-two Lee ball in \(\mathbb Z^7\) bijectively to the finite-plane ball, by the preceding uniqueness. For general integers \(d,r\ge1\), encode a vector of Manhattan norm at most \(r\) by its \(j\) nonzero coordinate indices \(I\subseteq[1,d]\), its ordered signs, and the increasing set of partial sums of absolute coordinate values \(J\subseteq[1,r]\). Interchanging \(I\) and \(J\) gives an involutive bijection between the radius-\(r\) ball in dimension \(d\) and the radius-\(d\) ball in dimension \(r\). The common count is \(\sum_j2^j\binom d j\binom r j\).

Taking \((d,r)=(7,2)\) gives a bijection with the 113 residues in \(X_7\), after applying the Gaussian quotient to the two-dimensional diamond. It sends root to root and respects negation. Its source root has 14 neighbors and its target root has four, so it cannot preserve all edges in both directions. The 112 nonzero vectors in the seven-dimensional ball also admit a named bijection with the roots of \(D_8\). Keep the 84 signed two-coordinate vectors, and send \(s e_i\mapsto s(e_i+e_8)\) and \(2s e_i\mapsto s(e_i-e_8)\) for \(1\le i\le7,\ s=\pm1\). This identifies the 28 remaining roots. For any odd prime power \(q\equiv1\bmod3\), the same norm-circle argument identifies the radius-two unit-distance ball with a Lee ball in dimension \((q+1)/2\), and its size is \(((q+2)^2+1)/2\).

## Four-regular factors and the graph zeta function

Over \(\mathbb F_{113}\), the four directions form a subgroup of \(\mathbb F_{113}^\times\). Its 28 cosets each give a spanning copy of \(X_7\). Distinct cosets have disjoint edge sets, and the copies partition all edges of \(K_{113}\). The subgroup of quadratic residues, of order 56, contains \(H\). Exactly 14 of the factors therefore form the undirected Paley graph, with the remaining 14 forming its complement.

Let \(\zeta=\exp(2\pi i/113)\). Additive characters give an adjacency eigenvalue \(\eta_D=\sum_{d\in D}\zeta^d\) for each multiplicative coset \(D\), of multiplicity four, besides the principal eigenvalue four. Distinct cosets have unequal sums: the difference polynomial has degree at most 112 and zero constant term, so it cannot be a nonzero multiple of the cyclotomic polynomial \(1+z+\cdots+z^{112}\). This accounts for all 113 eigenvalues. Applying the Ihara determinant formula gives
\[
 Z_{X_7}(u)^{-1}=(1-u^2)^{113}(1-4u+3u^2)
          \prod_{D\in\mathbb F_{113}^\times/H}(1-\eta_Du+3u^2)^4 .
\]
The eigenvalue at frequency 7 is \(2\cos(14\pi/113)+2\cos(16\pi/113)>4-4\pi^2/113>2\sqrt3\). Thus the diameter-optimal two-generator abelian example fails the Ramanujan bound. [Stark and Terras, graph zeta functions](https://www.sciencedirect.com/science/article/pii/S000187089690050X)

**Reproduction.** Run `python3 lee.py` here. The script measures metric shells and closed-walk counts from the adjacency relation at radii 1 through 15, compares the odd-cycle cut bound with the explicit parity cut, exhausts cuts at radii one and two, and checks all 28 factors on labelled edges. It also checks the two 113-point balls and their signed-coordinate bijection.
