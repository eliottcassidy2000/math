# The legs 9 and 15, tripling, and two commuting tournament insertions

For odd \(t\ge3\), the unique triple with odd leg \(t\) and consecutive other sides is
\[
 (t,b,c)=\left(t,\frac{t^2-1}{2},\frac{t^2+1}{2}\right).
\]
This follows from \((c-b)(c+b)=t^2\); consecutive sides give primitivity. The diameter-two Moore degree parameter is \(D(t)=(c+1)/2=(t^2+3)/4\). For a tournament write \(H(T)\) for its number of directed spanning paths. Chan–Pak Conjecture 6.2 asserts that its range is the positive odd integers with 7 and 21 removed. Both exclusions hold at every order. [Chan–Pak](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17) · [THM-1370, all-order exclusions](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)

## Which row could contain a missing count?

**PROVED.** When \(t=6k+3\),
\[
 D(t)=3B_k,\qquad B_k=1+3k(k+1)=1+\sum_{j=1}^k6j.
\]
The cofactor counts the sites of a radius-\(k\) hexagon on the triangular lattice. At \(t=9\) its seven sites give \(D(9)=21\); at \(t=15\) the next shell gives nineteen and \(D(15)=57\). In the second row the even leg is 112 and the hypotenuse is 113. The two cofactor values have different tournament outcomes. The two-vertex construction below realizes 19, its septuple 133, and the respective triples 57 and 399.

If \(U\oplus V\) directs all arcs from \(U\) to \(V\), a Hamiltonian path is a concatenation of one path in each, so \(H(U\oplus V)=H(U)H(V)\). The directed triangle gives a factor three. Thus every missing height \(3^a m\), with \(3\nmid m\), forces the missing height \(m\). When \(m=7\), all powers from \(7\cdot3^2\) on are attained: append directed triangles to a tournament of height 63. For an explicit 63, take the forward order on \(0,\ldots,6\) and add one vertex beating exactly \(0,3,4\). In particular **the least additional gap, if it exists, is coprime to three**. If that gap has the form \(D(t)\), its leg satisfies \(3\nmid t\). More generally \(D(6k+3)\) missing forces a smaller extra gap at \(B_k\), except at \(k=1\) where \(B_1=7\). The [prime and septuple reduction](../chanpak_prime_atoms_paired_septuples_20261202/README.md) gives the complementary restriction that a least extra gap is a prime or seven times a prime.

**CITED / PROVED consequence.** For a diameter-two Moore graph of degree \(d>2\), the eigenvalue gap \(t=\sqrt{4d-3}\) must be an odd integer. The difference of its two nonprincipal eigenvalue multiplicities is \(d(d-2)/t\). Since \(16d(d-2)=(t^2+3)(t^2-5)\), integrality forces \(t\mid15\). Thus the Petersen graph supplies leg 3 and degree 3, the Hoffman–Singleton graph leg 5 and degree 7. The remaining admissible leg is 15, of degree 57; existence of that graph is open. Leg 9 fails the multiplicity test. The degree-two pentagon has irrational gap \(\sqrt5\). Among the three nondegenerate integer candidates, only the degree 7 is missing as an ordinary tournament height. To attach a hypothetical extra gap to leg 15 would require an assignment of graph structure beyond this degree. [Hoffman–Singleton](https://people.orie.cornell.edu/dpw/orie6334/HoffmanS60.pdf) · [Recent status of degree 57](https://doi.org/10.3390/math14234318) · [Prior centered spectral construction](../moore_zero_set_centered_pythagorean_20261201/README.md)

The even leg has an additional interpretation inside the Moore graph itself. Each two-edge path extends to exactly \(d-1\) pentagons: after choosing another neighbor at one end, its unique common neighbor with the opposite end closes the cycle. Counting both orientations of the fixed path gives \(2(d-1)=b\), or 112 at the hypothetical degree 57. The related projective norm reading gives 211 at leg 15, also an attained ordinary path count. [Pentagon completions and the two norm readings](../eisenstein_odd_leg_chanpak_calibration_20261203/README.md)

All three entries already have a simultaneous odd-cycle interpretation. On residues modulo 113 use steps \(\pm1,\pm15\). The 112 nonzero sites occupy the seven shells about zero and the shortest odd cycle has length 15. Take seven steps of length 15 followed by eight of length 1 to exhibit one. The period vectors \((8,7),(-7,8)\) of the square grid give the matching lower bound. The [Lee graph proof](LEE.md) also describes the other odd-leg rows. The 113-vertex graph here has degree four; the potential degree-57 Moore graph would have 3,250 vertices. On the tournament side the hypotenuse itself admits a [one-vertex extension from 113 to 791](EXTENSION.md).

## Which steps on the triple family actually triple the degree?

**PROVED.** Literal simultaneous updates \((t,h)\mapsto(t+2,3h)\) starting from \((7,7)\) give \((9,21),(11,63),(13,189),(15,567)\). Every height from 63 on is realized. The [nine-site self-converse 567 witness](../chanpak_self_converse_core_20261118/encoder/RAY.md) gives another construction at 15. Under the degree formula itself, 7 occurs at leg 5 and 21 at leg 9. Among all \(7\cdot3^j\), only \(j=0,1\) occur as degrees: any \(D(t)\) divisible by three is divisible by three exactly once. The same argument shows that \(57\) is the only \(19\cdot3^j\) on the degree curve, since \(4\cdot19-3=73\) is nonsquare.

All occurrences of \(D(u)=3D(t)\) also have an exact description. They require \(u^2-3t^2=6\), so \(u=3y\) and \(t^2-3y^2=-2\). From \((t,y)=(1,1)\) repeatedly apply \((t,y)\mapsto(2t+3y,t+2y)\). This enumerates all positive odd solutions: when \(y\ge3\), the inverse \((2t-3y,2y-t)\) is positive and decreases \(y\), since \(3/2<t/y<2\) and \(t>y\). The first leg pairs \((t,u)\) are \((1,3),(5,9),(19,33),(71,123)\); 1 denotes the degenerate boundary. The corresponding degree pairs are \((1,3),(7,21),(91,273),(1261,3783)\). No degree can be the upper endpoint of one such pair and the lower endpoint of another, by the same divisibility by nine. Leg 15 is isolated here: neither 73 nor 681 is a square, excluding incoming and outgoing degree tripling.

There is also a way to carry an insertion to another Pythagorean row. Direct expansion gives
\[
 D(2x^2+1)=D(2x-1)D(2x+1).
\]
If one adjacent factor admits a one-vertex septupling and the other is an attained ordinary height, their ordered join has the same one-vertex septupling. At \(x=7\), the six-site board with masks \((42,28,25,48,33,6)\) realizes \(D(13)=43\). Combining it with the \(57\to399\) insertion at leg 15 gives a single insertion \(2451\to17157\) at leg 99. The exact factorization alone leaves the realization of each needed neighboring factor as a separate condition.

## Classification of the two-vertex tournament construction

**PROVED with a finite exhaustive step.** Take a tournament with two named vertices \(x,y\). Measure the four numbers after removing both, after restoring \(x\), after restoring \(y\), and with both restored. Up to isomorphism preserving the names, the number of order-\(N\) tournaments giving \((19,57,133,399)\) is
\[
             0\quad (N<10),\qquad 4\binom{N-8}{2}\quad(N\ge10).
\]
In every example \(x\) belongs to a cyclic triangle and \(y\) to a separate strong seven-vertex component with 133 paths. Removing \(y\) leaves 19 paths in that component.

**Construction.** Index six vertices from 0, with outgoing bitmasks \((2,40,3,5,15,29)\). They give 19 paths. Add \(y\) beating exactly 4 and 5. The resulting board has 133 paths, distributed by the position of \(y\) as \((12,18,24,22,25,15,17)\). Place a directed triangle in front of this board and name one vertex \(x\). Deleting \(x\) changes the first factor from three to one. This gives the four claimed counts on ten sites, fixing every arc already present at each insertion.

**Exhaustion.** The strong components of a tournament are totally ordered and their heights multiply. Busch's minimum for strong tournaments increases with the order, reaching 25 at seven sites, 225 at eleven and 625 at thirteen. Every height-19 board therefore has just one nonsingleton strong component. Enumeration of every labelled tournament on up to six sites gives exactly the six-site seed above and its converse, up to isomorphism; each has 720 distinct labellings. Hence a base on \(n\) sites is specified by the choice of seed and how many of its \(n-6\) singleton vertices precede it. [Busch, Corollary 1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf#page=4)

For each base test all masks by which one added vertex can beat old sites, retaining masks for \(x\) giving 57 and masks for \(y\) giving 133. Test every such pair with both directions of their mutual arc. The numbers in the last column count individual extensions of the base by \(y\) alone.

| Base sites | Base classes | Paired masks with an arc direction | Exact squares | Strong full boards among squares | Strong 133 extensions |
|---:|---:|---:|---:|---:|---:|
| 6 | 2 | 8 | 0 | 0 | 2 |
| 7 | 4 | 20 | 0 | 0 | 0 |
| 8 | 6 | 40 | 4 | 0 | 0 |
| 9 | 8 | 68 | 12 | 0 | 0 |
| 10 | 10 | 104 | 24 | 0 | 0 |

A strong top with 399 paths would have at most twelve sites, exhausting the tested base orders. If the top had just one nonsingleton strong component, both names would lie there: deleting a singleton component preserves the path count. Stripping all singleton components would then give a strong top with the same four readings. The zero column rules this out. As \(399=3\cdot7\cdot19\), and 7 and 21 are impossible heights, the only remaining nonsingleton-component heights are 3 and 133. The first is a cyclic triangle. Removing \(x\) leaves 133 paths, coprime to three, forcing \(x\) into that triangle. Removing \(y\) leaves 57, forcing \(y\) into the 133 component, where its deletion must leave 19.

Finally a strong 133 component has at most ten sites. The last column thus exhausts its marked possibilities: the seed extension and its converse, with a unique contact mask on each represented base. The converse reverses every arc, preserving the number of paths. All choices of \(x\) in the triangle are isomorphic. There are now two orders of the two nonsingleton components and two marked 133 components. The \(N-10\) singletons may be distributed over the three gaps in their order; each distribution determines a distinct marked isomorphism class. This proves the formula.

## What changes if only the upper edge must be strong?

There is a strong \(57\to399\) one-vertex extension. Start with outmasks \((78,116,120,114,97,1,32)\) and add vertex 7 beating \(1,2,3,5\). The old triangle on \(1,2,3\) can rotate, preserving every arc at both ends. This free action on spanning paths provides 19 and 133 actual orbits. Count them by the number of separate runs in which the path visits this triangle.

| Board | One run | Two runs | Three runs | Total orbits | Ordinary paths after deleting site 1 |
|---|---:|---:|---:|---:|---:|
| 57 paths | 9 | 10 | 0 | 19 | 19 |
| 399 paths | 31 | 78 | 24 | 133 | 109 |

For each fixed order outside the triangle and choice of its occupied gaps, the quotiented triangle fills one run in one way or two runs in two ways (depending on which run has length two). The remaining directed pair after deleting site 1 has these same filling counts. Three separate runs require all three sites. Thus the 24 three-run orbits account exactly for \(133-109\). On the seven-site board left by deletion, reversing the new vertex's contacts with \(5,0,4\) in order gives \(109\to123\to131\to133\), preserving the six original sites and their arcs. This demonstrates the distinction between an orbit count and an ordinary path count on the same extension.

**Reproduction.** In this directory run `python3 -B tripling_witness.py` for independent permutation counts, rotation classes by runs, the three flips, and a bounded check of the Pell enumeration. Compile `c++ -std=c++20 -O3 tripling_square.cpp -o /tmp/tripling-square` and run `/tmp/tripling-square` for the two seed orbits and all entries of the finite exhaustion. The C++ count ends a path at each possible vertex of each subset; the Python witness checks the defining arc predicate on permutations.
