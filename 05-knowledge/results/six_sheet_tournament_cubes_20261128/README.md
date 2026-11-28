# Six quintic sheets as tournament vertices: outer marks and the first extension

2026-11-28. The six [complementary-pentagon resolvent sheets](../monogenic_pentagon_resolvent_20261128) give an exceptional relabeling group on six tournament vertices, not a preferred orientation. They nevertheless pick out exact structures: a six-sheet marking with **280** classes at order six, and a dimension-three arc cube at each triple-transposition match. On all such cubes at order six, a single arc can never give step \(+2\). One extra vertex suffices: a strong pair has counts **131 and 133**, with the difference carried by a directed pentagon, not a new seven-cycle.

## 1. Six sheets give a new marking, not six canonical arrows

Write \(K\le S_6\) for \(S_5\) acting on the six partitions of the edges of \(K_5\) into complementary pentagons. This is the transitive \(S_5\) in the [outer automorphism construction of Howard–Millson–Snowden–Vakil](https://arxiv.org/abs/0710.5916). The action of \(S_6\) on the six cosets of \(K\) is the other six-point action; it is not the action on the tournament's own vertices. A \(K\)-orbit of labeled tournaments is a tournament equipped with one such coset mark up to simultaneous relabeling. No orientation can be fixed by \(K\), since an involutory vertex permutation swaps a pair and reverses its arc.

Now use a distinguished packet of six vertices in an \(n=6+r\) vertex tournament, with the \(r\) outside vertices held individually fixed. The number of orbits of the full orientation space under this packet's \(K\) is
\[
\frac{
2^{\binom n2}
+20\,2^{\binom r2+2r+5}
+24\,2^{\binom r2+2r+3}}{120}.
\]
Only odd-order relabelings can fix a tournament: an even-order one would give an involution in its automorphism group. The 20 order-three elements of the abstract \(S_5\) act as \(3^2\) on the packet, with 5 orbits of internal edges; the 24 order-five ones act as \(5\,1\), with 3 internal edge orbits. Each has two orbits on packet vertices, contributing two free bits of incidence per outside vertex. Odd-order edge orbits never reverse a pair internally, so each supplies one orientation bit. This proves the formula by Burnside. It also shows that each independently uniform new outside incidence row preserves a given nonidentity packet symmetry with probability \(2^2/2^6=1/16\). That is a statement about **this packet's** symmetry, not the full automorphism group of the enlarged tournament.

At \(r=0\) the 56 ordinary classes refine into 280. The ratio five hides a nonuniform splitting:

| Ordinary order-six class type | Ordinary classes | Marks up to automorphism per class |
|---|---:|---:|
| Trivial automorphism group | 41 | 6 |
| \(C_3\) moving just one triple | 10 | 2 |
| \(C_3\) moving two triples | 2 | 4 |
| \(C_3\times C_3\) | 1 | 2 |
| \(C_5\) | 2 | 2 |

The middle columns are independently enumerated in replay. The last column is the orbit count on the six cosets under the tournament stabilizer. In the outer action, an ordinary 3-cycle becomes \(3^2\), and the two types are exchanged. For instance the action of \(S_6\) on these cosets is faithful (a normal subgroup contained in \(K\) cannot contain \(A_6\)); the three-cycle types are the only order-three classes, and an element of \(K\) with original type \(3^2\) corresponding to a three-cycle of its \(S_5\) fixes a mark and hence has outer type \(3\,1^3\). A two-dimensional 3-subgroup remains a Sylow 3-subgroup on six points and has two orbits of size three. An order-five element always has shape \(5\,1\). This is why merely multiplying the ordinary class count cannot recover the marked distribution.

## 2. A quintic transposition has a literal cost of three arcs

A transposition of the five original labels acts on the six sheets as a product of three swaps. Fix one such permutation \(\tau=(01)(23)(45)\), extended by the identity off the packet. Its three paired internal edges **must** be reversed by relabeling, irrespective of their orientations. Every other changed edge comes with its length-two orbit mate. There are \(6+3r\) such edge orbits; the \(\binom r2\) outside edges are fixed. Consequently, for uniform independent orientation of the whole tournament, the distance between \(T\) and \(\tau T\) is exactly
\[
3+2\,\mathrm{Binom}(6+3r,\tfrac12).
\]
The events for different two-edge orbits involve distinct bits, which gives the independence. The minimum distance is 3, so the relabeling cannot itself be one step in the single-flip metagraph.

At minimum distance, freeze all edges outside the three paired internal ones. Each allowed frozen setting gives a literal 3-cube of orientations with a marked involution that sends each vertex to its antipode. There are \(2^{\binom r2+6+3r}\) such cubes. With paired arc signs \(s_i=\pm1\), the Hamiltonian count on each has the exact form
\[
H(s_1,s_2,s_3)=A+B_{12}s_1s_2+B_{13}s_1s_3+B_{23}s_2s_3.
\]
Indeed relabeling gives \(H(-s)=H(s)\), killing all odd Fourier degrees. This is true at every outside order, even when the outside incidence is not uniform between the three pairs. There can be at most four distinct heights. The quotient of the 3-cube by the antipodal involution has a unique edge between each two distinct quotient vertices: any two non-antipodal sign orbits have minimum representative distance one. Thus checking all six differences between the four antipodal readings tests the possibility of a literal \(+2\) edge.

## 3. The first extra vertex opens a \(+2\) move

The exact order-six census is small: 64 frozen settings for a fixed matching. Their sorted lists of four readings, counted with repetitions, are
\[
\begin{array}{c|r}
(1,1,1,1)&6\\
(5,5,5,5)&12\\
(29,29,29,33)&24\\
(33,33,37,37)&12\\
(41,41,41,45)&8\\
(45,45,45,45)&2
\end{array}
\]
Each list is constant mod 4, so no literal step 2 is possible in this restricted six-sheet cube. This does **not** forbid \(+2\) edges in general at order six. At order seven, the exhaustive \(512\)-setting census has 272 settings with no qualifying quotient edge, 192 with two, and 48 with four.

For a concrete witness, orient the seven labels \(0,\ldots,6\) forward, except for reversals on \((0,5),(0,6),(1,4),(1,6)\). It has 133 Hamiltonian paths. Reverse \((0,1)\) as well to get 131. Both are strong. The extra vertex beats both 0 and 1 and loses to the four remaining packet vertices, so its links respect \(\tau\). Deleting that vertex gives a six-sheet cube with readings \((33,33,37,37)\), and the arc \((0,1)\) has change \(-4\) there. The change in the full host is \(-2\).

For the explanation, the [odd-cycle packing expansion](https://arxiv.org/abs/2307.05569) gives \(H=1+2(C_3+C_5+C_7)+4D_{3,3}\) on seven sites. Here \(C_l\) is the number of directed simple cycles of length \(l\), and \(D_{3,3}\) counts unordered disjoint triangle pairs. The two hosts have data \((12,27,11,8)\) and \((12,26,11,8)\). The seven-cycle count does not budge; it is the pentagon count that supplies the net unit. This continues the [earlier cycle-profile comparison](../finite_zeta_and_moore_pentagon_boards_20261128), now with a prescribed involution and the first successful exterior order. Appending an ordered transitive suffix extends the literal pair with the same counts to every order at least seven, though those larger tournaments need not be strong. This is stability of one marked edge, not a general inverse for Hamiltonian counts.

Run python3 replay.py for the standard and marked orbit census, direct Hamiltonian subset DP on the 576 cubes, and independent cycle pack readouts and strongness for the witness.
