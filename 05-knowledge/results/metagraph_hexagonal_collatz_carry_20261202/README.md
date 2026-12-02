# A hexagonal cover of three actual metagraph lines

The [native Collatz lattice work](../collatz_hexagonal_growth_20261102/README.md) proves a capacity obstruction to uniformly local embeddings of whole integer predecessor trees and keeps track of shared halving tails. The [Eisenstein-clock work](../overnight_research_20261029/EISENSTEIN_CLOCK_JOINS.md) retains two genuine carries rather than replacing them by a norm. Here those ideas give an exact **finite cover of a genuine piece of the tournament metagraph**. Its nonbacktracking returns distinguish geometric closure from arithmetic closure, at a sharp length.

## Three perspectives give the three matching colors

In the [order-six bundle data](../metagraph_black_line_bundles_20261201/README.md), use the two *original* tournament classes with least masks 42 and 92 (not the merged converse classes). There are four parallel black lines between them. Choose the three with tiling endpoints
\[
(42,981),\quad (60,963),\quad (195,828).
\]
These are concrete complementary mask pairs. Any arriving line at one of the two classes leaves two permissible outgoing colors when immediate reversal of that exact line is forbidden. This is the two-perspective move of the [preceding zeta note](../metagraph_two_perspective_zeta_20261202/README.md). The unselected fourth line is not part of this subgraph.

Let \(\rho=\exp(\pi i/3)\). Over the two classes put fibres \(L_x,R_x\) with \(x\in\mathbb Z[\rho]\), and make the three lines into matchings with displacements \(0,1,\rho\):
\[
L_x\longleftrightarrow R_{x+c},\quad c\in\{0,1,\rho\}.
\]
This is the honeycomb graph: put the \(L\) vertices at the triangular lattice sites \(x\) and the \(R\) vertices at \(x-(1+\rho)/3\), the centers of the consistently oriented elementary triangles. The three neighbors are equally spaced about each vertex. Projection forgets the fibre but retains the actual marked metagraph line. The fibre sites are additional registers, not tournaments themselves.

## The Collatz carry and the shortest modular alias

Use the affine companions \(A(x)=3x+1,\ D(x)=2x\). Algebraically
\[
DA(x)=6x+2,\qquad AD(x)=6x+1.
\]
Thus their two orders differ by one exact carry. As a rational affine word, \(DAD^{-1}A^{-1}\) is translation by one; conjugating by \(D^j\) makes this translation by \(r=2^j\). These are formal block identities. They do not say both words are legal guarded Collatz trajectories at a common input. In particular one should compile the translations before reducing modulo a number divisible by 3, rather than attempting division by 3 in that ring.

For any integer \(r\ge2\), specialize the two carries \(1,\rho\) to \(1,r\) modulo
\[
m=r^2-r+1.
\]
Since \(\rho^2-\rho+1=0\), this is a ring quotient with kernel \((r-\rho)\) and is exactly \(\mathbb Z/m\mathbb Z\) (substitution in the polynomial presentation gives both assertions). The finite honeycomb cover therefore has two shores of size \(m\) and matching colors \(0,1,r\). It has a sixfold symmetry: \(L_x\mapsto R_{rx}\), \(R_y\mapsto L_{ry-r}\) permutes colors by \(c\mapsto r-rc\), namely \(0\to r\to1\to0\). On each shore the square is affine with multiplier \(r^2\), and its cube is the identity since \(1+r^2+r^4=0\bmod m\).

**Sharp alias theorem.** The first closed walk in the finite cover that does not close in the infinite honeycomb has length \(2r\). It can be chosen *simple and nonbacktracking*. For the lower bound, group any such walk into \(k\) pairs of steps. Each pair moves its \(L\)-fibre by the difference of two colors, hence by a vector of Euclidean length at most one. The total nonzero displacement lies in \((r-\rho)\). Every nonzero vector in that ideal has length at least \(\sqrt{m}>r-1\), because nonzero Eisenstein integers have integral norm at least one. Thus \(k\ge r\). Equality is achieved with \(r-1\) two-step moves of color sequence \((1,0)\), followed by \((1,\rho)\). The total displacement is \(r-\rho\); cyclically consecutive colors differ, so no exact line has been undone. The infinite path has no repeated sites, by its explicit coordinates; a repeated site in the finite cover before closure would create a shorter nonzero-displacement return, which the lower bound forbids.

| Collatz companion scale \(r\) | Residues \(m\) per shore | First modular but not geometric return |
|---:|---:|---:|
| 2 | 3 | 4 |
| 4 | 13 | 8 |
| 8 | 57 | 16 |
| 16 | 241 | 32 |

For \(r\ge4\) all returns of length less than that cutoff lift closed. The ordinary local hexagons close upstairs already. Here **57 is the norm \(8^2-8+1\)** and a fibre size, not a vertex degree: the cover is cubic, has 114 vertices at that value, and is not a degree-57 Moore graph.

## Matrix readout

For the finite cover, Fourier diagonalization on the fibres gives one \(2\times2\) block per character, with off-diagonal entry \(1+\zeta^\ell+\zeta^{r\ell}\) and its conjugate, where \(\zeta\) is a primitive \(m\)-th root. Since the cover is cubic, the preceding nonbacktracking determinant formula gives its inverse zeta:
\[
(1-u^2)^m
\prod_{\ell=0}^{m-1}
\left[(1+2u^2)^2-u^2\left|1+\zeta^\ell+\zeta^{r\ell}\right|^2\right].
\]
The unquotiented two-carry read instead uses separate variables for \(1\) and \(\rho\) and takes the zero-displacement coefficient. Through length \(2r-1\) at a specified starting site, the two readings agree on closure; at length \(2r\) the modular reading gains an explicit extra cycle. Thus even after exactly forbidding backtracking, dropping carry information adds returns. This isolates a testable information loss distinct from forgetting the arrival perspective, and does not assert any closure, convergence, or cycle classification for full Collatz.
