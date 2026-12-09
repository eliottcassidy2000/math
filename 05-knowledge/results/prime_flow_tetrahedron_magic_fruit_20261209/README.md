# Prime-current tetrahedra, fruit return, and a planar square obstruction

**Proved here:** a dual tetrahedral potential description with exactly 24 full-support chambers, an exact prefix update and robustness rule, and a squareclass obstruction to realizing the six opposite edge squares in a rational plane. **Finite-exact:** all prime endings through two million, including four actual \(4\to5\) refinements. The prime-consecutive current's limiting signs remain conditional; the \(3\times3\) magic-square-of-squares problem remains open.

This extends the [three prime-ending probes](../prime_ending_divisor_transport_20261209/FLOW_AND_COMPARISON.md), the concurrent [signed Collatz wheel currents](../prime_ending_collatz_wheel_currents_20261209/README.md) and [conditional prime cone and all-order gap at seven](../prime_ending_collatz_wheel_currents_20261209/ASYMPTOTIC_AND_GAP.md), the [fruit tetrahedron and signed Smith return](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md), the [twin ghost rails](../simplex_tournament_mod18_20261205/GHOST-COLLATZ-TWIN-RAILS.md), the [p²qr 18/20 pairing](../twin_sandwich_18_dyadic_and_42_common_return_20261209.md) and the [prime-ending quartet](../decimal_prime_quartet_aliquot_circuit_20261209/README.md). The fruit equation is the one in [Bremner–MacLeod](https://publikacio.uni-eszterhazy.hu/2858/1/AMI_43_from29to41.pdf); the square obstruction below is for a specified lift, not a general nonexistence claim for magic squares.

## 1. Why nonzero directional imbalances must give the five-path board

For a closed word on the four ordered endings \(0,1,2,3\), meaning \(1,3,7,9\), let \(J_{ij}\) count transitions \(i\to j\) minus \(j\to i\). Then \(J\mathbf1=0\). Orient each nonzero edge by its sign and give it its positive absolute weight. No one-way nonempty cut is possible, because the signed flux through the cut sums to zero. In particular if **all six entries are nonzero**, the tournament is strongly connected. On four vertices there is just one strong tournament, with five Hamiltonian paths. This explains \(H=5\) without a prime distribution theorem; primes are still needed to decide whether all six margins are nonzero and which labeled orientation occurs. Over all possible closed words, none of the 24 strong labeled orientations is forbidden.

**Use the dual tetrahedron to read all chambers.** Orient its four faces as the boundary of the ordered tetrahedron \(0,1,2,3\), face \(i\) omitted with sign \((-1)^i\). Every integral current is the sum of these four face boundaries with integer coefficients \(\phi_i\), unique modulo adding a constant. This follows by taking \(\phi_0=0\), \(\phi_1=-J_{23}\), \(\phi_2=J_{13}\), \(\phi_3=-J_{12}\); the other three values follow by conservation. Equivalently,
\[
(J_{01},J_{02},J_{03},J_{12},J_{13},J_{23})
=(\phi_2-\phi_3,\phi_3-\phi_1,\phi_1-\phi_2,\phi_0-\phi_3,\phi_2-\phi_0,\phi_0-\phi_1).
\]
The six walls are exactly the six equality planes of the four face coordinates. The 24 orders of the \(\phi_i\) give 24 full-support chambers. Within one chamber the three **positive adjacent face gaps** \(a,b,c\) are a natural rooted set of three children readings. The six magnitudes are \(a,b,c,a+b,b+c,a+b+c\). A different choice of root does not change the six absolute differences; a different order chamber can change all signs. Also \(\operatorname{Pf}(J)=0\), or \(J_{01}J_{23}-J_{02}J_{13}+J_{03}J_{12}=0\), since \(J\) is skew and has \(\mathbf1\) in its kernel. This is a rank relation, not an equality of the opposite-square sums.

**The digit process moves by a single face at a time.** Appending a letter replaces the current return edge to the first letter by two edges through the new letter. The difference is the oriented triangle (old last, new, first), or zero if a label repeats. Thus the potential walk changes one face coordinate by one unit at each nontrivial step. A labeled orientation changes only by crossing a tie plane. The minimum number of abstract oriented triangle insertions needed to create any tie is exactly \(\min(a,b,c)\): one insertion changes any entry by at most one, and repeating a triangle containing a chosen smallest edge in the opposing sense attains the bound. These insertions are possible in a marked closed word but need not be prime transitions.

For primes through 2,000,000, retaining all primes with a reduced ending (including 3), the six entries above are
\[
                    (3436,2629,-6065,747,2689,3376).
\]
Consequently \(\phi=(0,-3376,2689,-747)\) and the adjacent gaps are \((2629,747,2689)\). The first tie-free prime prefix ends at 61; the **last** prefix with a tie within this exact sieve ends at 1901. After that, each appended ending steps inside the same chamber through the tested range. The final word needs 747 abstract triangle insertions to create a tie. This is not an unconditional theorem for all further primes.

## 2. Which primes pay the margin, and what happens on the fifth vertex

The small-gap explanation alone can even predict the wrong sign. On \(3\leftrightarrow7\) through the bound, **gaps at most eight** contribute \(-2498\), while the rest contribute \(+3245\), giving the final \(+747\). No closing-edge correction touches this particular pair because the first and final primes in this window both end in 3. The [concurrent wheel calculation](../prime_ending_collatz_wheel_currents_20261209/README.md) produces positive coordinates for a thinned periodic sieve and extracts actual disjoint quartet blocks. Those are useful mechanisms, not a proof that all the remaining contributions are modeled by them. The [Lemke Oliver–Soundararajan conjecture](https://arxiv.org/abs/1603.03720) implies the asymptotic chamber as derived in the concurrent [asymptotic note](../prime_ending_collatz_wheel_currents_20261209/ASYMPTOTIC_AND_GAP.md); the leading symmetric repeat bias does not decide the antisymmetric tournament. This keeps conservation, heuristic, and computation separate.

Keep five labels by splitting **exactly one** of the four endings into its two lifts mod 20 and leave all the other endings unsplit. Use the same closed actual prime word. Every choice is tie-free through the final bound in this sense: its final \(5\times5\) current has no zero off-diagonal term. The Hamilton counts and smallest edge magnitudes are
\[
 \begin{array}{c|c|c}
 \text{ending split}&H&\text{smallest magnitude}\\\hline
 1&11&102\\
 3&9&20\\
 7&9&2\\
 9&11&39
 \end{array}
\]
The split at 7 is thus real but has just a two-unit margin. The jump past **seven paths** is structural: a conserved tie-free five-board is strong, has a directed Hamilton cycle, and has at least three cyclic triangles, since every degree is between 1 and 3 and \(\sum\binom{d_i^+}{2}\le7\). The odd-cycle formula then gives \(H\ge1+2(3+1)=9\). The concurrent proof extends the absence of 7 to all orders by the five-cycle argument in strong components and multiplicativity across components. The finite prime experiment confirms actual instances of the transition; it does not prove any new unrestricted Chan–Pak coverage.

## 3. Ghost axes and fruit: what the mirror keeps and what it drops

Negation conjugates the shortcut \(3n+1\) map on negatives to the \(3n-1\) map on positive magnitudes, with parity fixed. On the residue data the corresponding marked reflection reverses the ordered word and sends \(r\) to \(-r\bmod10\). This is a genuine mirror of the two signed rails, not a statement that negating primes preserves their positive adjacency order. In the observed chamber write the adjacent face gaps as
\[
                      (a,b,c)=(y-z,x,y+z).
\]
For the labeled mirror in the concurrent Q/B/G frame, \(z\) changes sign and \(x,y\) do not. At the cutoff these coordinates are \(x=747,y=2659,z=30\). The **fruit functional**
\[
 F(a,b,c)=\frac a{b+c}+\frac b{a+c}+\frac c{a+b}
\]
does not see which ghost side is positive. Yet it sees its exact penalty:
\[
 F(y-z,x,y+z)-F(y,x,y)
   = \frac{2(x+2y)z^2}{(x+y)((x+y)^2-z^2)} .
\]
This is positive and even in \(z\) in the strong chamber \(x>0,y>|z|\); for the actual current it is about \(0.0002763141\). The mirror-only repair loses first-order sign and keeps second-order cost. In the [fruit circuit](../fruit_tetrahedron_smith_20261206/TETRAHEDRON.md), the reciprocal series resistances of \(a+b,b+c,c+a\) need a separate **negative** return edge to cancel at a chosen target. This is the right comparison: preserving a symmetric scalar does not preserve the phase of a return. We have not identified this prime-derived rational fruit score with the fruit problem's integer target.

On the twin rail, the same two signs applied **inward** to \(m-1,m+1\) preserve the half-gap 1 and send \(m\) to \(3m/2\). The next pair is odd precisely when \(4\mid m\); this extra bit is not seen by the 210 wheel and is restored at 420. The earlier exact examples \(2,4,8\) are respectively the unit flank, the exceptional twins, and the square flank. For any longer stretch the [old rail-segment sieve](../simplex_tournament_mod18_20261205/GHOST-COLLATZ-TWIN-RAILS.md) subtracts the forbidden residues \(\pm(3/2)^{-j}\) at each prime. At 5 all stages see the same pair, while at 7 the three stages already exhaust all six nonzero residues. This is a graph of legal signed motion and a real local restriction, not a mechanism guaranteeing primality.

### The \(p^2qr\) stock quotient has a literal short ghost loop

For distinct primes \(p,q,r\), the exponent grid of \(p^2qr\) is the graph \(P_3\square C_4\) with 12 vertices and 20 edges; mark each step by the prime it changes. Complementary divisors act by \((a,b,c)\mapsto(2-a,1-b,1-c)\). The action on vertices and edges is free, so the folded graph has six vertices and ten edges **with multiplicities**, but only nine binary-support edges. The doubled edge is in the center slice \(a=1\); the middle four-cycle has become a two-edge loop with the two different prime labels \(q,r\). In the actual grid that two-step path ends at the **opposite** middle vertex. Only traversing the projected loop twice gives a true return. This gives a stock-grid reason to retain both directions instead of hiding one as an adjacency duplicate. The old examples \(342=3^2\cdot2\cdot19\) and \(820=2^2\cdot5\cdot41\) have the same grid and different aliquot sums \(\sigma=780,1764\), respectively. The weights and primes do not follow from the binary support.

## 4. Magic square of squares: the six comparisons need genuinely new directions

In any order-three magic square, entries opposite across its center sum to twice that center. If the sorted face coordinates are on a line with positive gaps \(a,b,c\), the three opposite-edge matchings of the tetrahedron have squared-length sums
\[
 S_1=a^2+c^2,\quad S_2=(a+b)^2+(b+c)^2,\quad
 S_3=(a+b+c)^2+b^2 .
\]
The strict differences are \(2b(a+b+c)\) and \(2ac\). Our prime step gives \(14,142,362;\ 23,203,472;\ 37,342,234\). So **one cannot place those six squared comparisons into three opposite cells pairs** of a magic square. This failure is not lack of enough signed circulation; it occurs already over the reals on the line.

What does a rational higher-dimensional lift have to do? For four points \(P_0,\ldots,P_3\), take the three Hadamard differences \(U=(P_0+P_1-P_2-P_3)/2\), \(V=(P_0-P_1+P_2-P_3)/2\), \(W=(P_0-P_1-P_2+P_3)/2\). The pairs of opposite edges have vectors \(U\pm V,U\pm W,V\pm W\). Their squared sums agree iff
\[
                       \|U\|^2=\|V\|^2=\|W\|^2=L^2 .
\]
The candidate magic center is \(m=2L^2\); the three signed departures are \(2\langle U,V\rangle,2\langle U,W\rangle,2\langle V,W\rangle\). A planar rational lift can equalize these sums before imposing that the numbers are squares. For instance take three rational unit directions \((1,0),(3/5,4/5),(5/13,12/13)\), scale by the rational matrix that multiplies their complex coordinates by \((1+i)/2\), and invert the Hadamard differences. This sets \(m=1\) with six distinct positive rational squared lengths. It does not make the lengths rational.

**New planar squareclass obstruction.** No rational positive-definite plane supports a nondegenerate triple of such directions with a rational square center and **all six** chord lengths rational. To prove it, write \(m=C^2\), and consider one pair. Normalize \(U,V\) to their common radius; let \(z\) be the unit rotation between them. Set \(A=\|U+V\|/C,\ B=\pm\|U-V\|/C\), with the sign chosen for orientation. Then \(A,B\) are rational, \(A^2+B^2=2\), and \(z=(A+iB)^2/2\). If no pair is nonparallel the proposed six squares are degenerate. Otherwise choose a nonparallel pair. Its orthogonalized rational basis has equal-length axes after dividing the perpendicular coordinate by the nonzero rational \(AB\), giving a common rational complex chart for all three vectors, even if the originally supplied plane was merely a rational metric subspace of a larger space.

In this chart the permitted rotation ratios lie in \(i\,\mathbb Q(i)^{\times2}\), since \((1+i)^2=2i\). Conversely every such unit rotation ratio has rational complementary chord lengths on this normalization, by reversing the formula. The class of \(i\) is not a square in \(\mathbb Q(i)\) (its two square roots have coordinates with denominator \(\sqrt2\)). Consequently **each permitted edge changes one fixed squareclass**, and two edges have square relative ratio, so a third cannot close a triangle. In fact the entire allowed-chord graph is a union of complete bipartite components, paired cosets of the norm-one square subgroup. This is why a single planar position for each of three arms cannot carry all the necessary lifts; a nondegenerate metric realization of the three squared opposite pairs would require dimension at least three.

A magic square still requires a fourth opposite pair and its two independent linear conditions (the four departures are, up to placements and signs, \(a,b,a+b,a-b\)). We neither exhibit a rank-three solution to this restricted scheme nor claim that general order-three magic squares must be constructed in this way. The actual bridge is an exact pair of geometry tests: **rank one forbids the equal sums; rank two permits equal sums but forbids this simultaneous square lift**. See [Rome–Yamagishi](https://arxiv.org/abs/2406.09364) for the distinct theorem in sizes at least four.

Replay: node replay.cjs. It checks the finite sieve, wall data, four actual refinement tournaments, and the folded stock-grid ghost loop.
