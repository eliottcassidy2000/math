# A Farey-edge certificate against Fermat candidates

There are two different questions: \(F_5=2^{32}+1\), the sixth *entry* in the Fermat sequence, is composite; whether there is a sixth *prime* somewhere later remains open. What follows is a graph-geometric certificate for the former, a uniform test for subsequent indices, and a necessary restriction on where a second Pythagorean route can appear. It is not a proof that all later entries are composite. [Cyclotomic primes](https://www.sciencedirect.com/science/article/pii/S0022314X25001258) summarizes the known composite stretch \(F_5,\ldots,F_{32}\). This extends the [Berggren, Bott and Pollock comparison](fermat_bott_simplex_pollock_20261209.md) and the [near-axis Petersen–Berggren charts](petersen_berggren_89_chambers_20261208/README.md). [Exact replay](../../04-computation/fermat_farey_edge_and_leg_fence_replay_20261209.js).

## 1. A label on a real graph edge

Take the positive Farey graph: vertices are primitive positive lattice vectors \(v=(a,b)\), viewed as slopes, and \(v\sim w=(c,d)\) iff \(|ad-bc|=1\). On an edge put the **dot-product label** \(M=ac+bd\). Lagrange's determinant identity gives
\[
 (a^2+b^2)(c^2+d^2)=M^2+1.
\]
So finding an interior edge labelled \(M_n=2^{2^{n-1}}\) certifies \(F_n\) composite. In complex notation, \(v\) and \(w\) give \(M\pm i\) using one conjugate; reflecting one of those directions gives the second lattice point
\[
 (u,v')=(ac-bd,\ ad+bc),\qquad u^2+(v')^2=M^2+1.
\]
For a general edge the reflected point's gcd must be checked; the factorization certificate itself never needs that qualifier.

Conversely, if \(M^2+1\) is composite for \(M\ge2\), choose a prime divisor \(p\le\sqrt{M^2+1}\). A genuinely geometric construction of an edge uses the index-\(p\) lattice \(\{(x,y): x\equiv My\bmod p\}\). Its vector norms are multiples of \(p\). A disk of radius slightly less than \(\sqrt{2p}\) has area greater than \(4p\), so Minkowski supplies a nonzero vector of norm \(p\). Take absolute coordinates \(a,b>0\) of this vector. One sign \(\varepsilon\in\{\pm1\}\) makes
\[
 c=(aM-b\varepsilon)/p,\qquad d=(bM+a\varepsilon)/p
\]
integers, from \(a\equiv\pm Mb\bmod p\). These are positive since \(a,b<M\), satisfy \(ad-bc=\varepsilon\), and have dot product \(M\). Thus the existence of the **edge** is equivalent to compositeness, not merely a heuristic. The previous [primitive Gaussian split theorem](fermat_bott_simplex_pollock_20261209.md) gives an equivalent two-*primitive*-triple statement for Fermat norms by reflecting an entire prime-power allocation, not an arbitrary single copy of a factor.

## 2. The first possible edge for \(F_5\) and its entire fan

Every prime factor \(p\) of \(F_5\) gives \(\operatorname{ord}_p(2)=64\). So \(p\equiv1\bmod64\), and then 2 is a square mod \(p\), strengthening this to \(p\equiv1\bmod128\). Below and including 641 the only prime possibilities in that progression are 257 and 641. At 257, \(2^8=-1\), so \(2^{32}=1\), not \(-1\). The modulus 641 is reached by the short lattice direction \((25,4)\), of norm \(25^2+4^2=641\). This gives an ordered, small search rather than guessing a large factor; compare the [historical factorization discussion](https://maths-people.anu.edu.au/brent/pd/rpb161.pdf).

Start at its Farey neighbor \((6,1)\), since \(25\cdot1-4\cdot6=1\). The whole fan on this side of the edge is
\[
 w_t=(6,1)+t(25,4),\qquad M_t=154+641t.
\]
The wanted label 65,536 occurs at \(t=102\), with \(w_{102}=(2556,409)\). The norms are 641 and 6,700,417. Reflecting gives the alternative point \((62264,20449)\); it has gcd 1 (computed by Euclid), and has opposite coordinate parity. The original point was \((65536,1)\). The dot label and determinant provide an exact certificate that the two points have the same norm.

Here the analogue of a “leg” is a whole fan, not just one coincidental lattice edge. The reflected points lie on
\[
 (146,49)+t(609,200),\qquad
 \det\big((609,200),(146,49)\big)=641.
\]
Its direction is the pair of primitive Pythagorean legs of the short chart \(25,4\) with hypotenuse 641. The angular difference between the Farey neighbors is given exactly by \(\tan(\theta)=1/M_t\); the reflected angle adds twice the angle of \((25,4)\) to that small difference. A fixed fan cannot itself handle every index: its norm divides the Fermat entries it hits, and different Fermat entries are coprime.

## 3. Two rails, first visits, and the exact alternative tree route

In the Euclid-coordinate Berggren tree use
\[
 A(m,n)=(2m-n,m),\quad B(m,n)=(2m+n,m),\quad C(m,n)=(m+2n,n)
\]
from \((2,1)\). These are the three children, while the root mark determines the inward direction. The \(C\)-rail \(n=1\) is the natural near-axis chart: \((M_n,1)\) is at depth \((M_n-2)/2\) there. The \(A\)-rail \(m-n=1\) preserves the gap; write \(L=m+n\). Its hypotenuse is \((L^2+1)/2\). If this equals \(M_n^2+1\), then
\[
 (L-1)(L+1)=2M_n^2.
\]
Both factors are powers of 2 and differ by 2, so they must be 2 and 4. This rail hits exactly one Fermat hypotenuse, 5, at the initial triple. In particular any prime odd leg occurs at most once among Fermat-hypotenuse triples: a prime odd leg forces \((m-n)(m+n)\) to have first factor 1, so it lives on this same rail.

For \(F_5\) the canonical depth is 32,767. The other point has exact address \(A^{90}B^2CA^{22}C\), depth 116, with operations read from left to right. For \(F_6\) the second point \((4046803256,1438793759)\) has depth 128, against canonical depth 2,147,483,647. The replay lifts one known factor to an actual Farey edge and checks a second primitive point for each \(F_5,\ldots,F_{12}\); factors and historical context are recorded in [Keller's status table](https://homes.cerias.purdue.edu/~ssw/keller.html) and [Brent's factor certificates](https://maths-people.anu.edu.au/~brent/pd/rpb066a.pdf). Run lengths are checked without replaying the enormous unary rails one step at a time.

## 4. A rigorous fence near the \(n=1\) rail

For any other positive lattice point, put its larger coordinate \(u=M-j\) with \(M=M_n\) and positive offset \(j\). Its smaller coordinate must satisfy
\[
 (v')^2=2Mj-j^2+1. \tag{1}
\]
This is a distance-to-the-axis test, not a search for a factor. It rules out broad families of early steps.

* Put \(j=2a^2\), \(a\ge1\). For \(n\ge2\), \(M\) is a square. If \(a^3<\sqrt M\), (1) is strictly between the squares \((2a\sqrt M-1)^2\) and \((2a\sqrt M)^2\). Thus all those offsets fail on size alone.
* Modulo a divisor of an earlier Fermat entry \(F_i\) with \(i\le n-2\), \(M=1\), so (1) requires \(2-(j-1)^2\) to be square. Modulo a divisor of \(F_{n-1}\), \(M=-1\), so it requires \(2-(j+1)^2\) to be square. This follows from \(F_0\cdots F_{n-2}=M-1\) and \(F_{n-1}=M+1\). A Jacobi symbol \(-1\) is sufficient to reject, even without factoring a modulus. Modulo \(4096\), \(M=0\) for \(n\ge5\), giving an independent dyadic test.
* For all \(n\ge6\), the dyadic test plus the fixed moduli \(3,5,17,257,65537\), and the spacing rule, rule out **every positive \(j<492\)**. For \(n\ge8\), adding factors of \(F_5,F_6\) rules out **every \(j<8672\)**. These are uniform lower bounds on the first allowed offset, not guaranteed hits at their boundaries.

One may use the full \(M\pm1\) symbols without assembling either enormous modulus. Strip the power of 2 from the two numerators \(2-(j\mp1)^2\) and use quadratic reciprocity: for \(n\ge3\), \(M-1\equiv7\bmod8\), \(M+1\equiv1\bmod8\), so the two symbols only need a sign and \(M\bmod d\) for the fixed odd parts \(d\) of the numerators. Thus for a fixed \(j\) the passing indices are eventually periodic under the finite-register squaring map \(M\mapsto M^2\). The replay verifies the reduced symbols against the full moduli and finds the first surviving offsets under these tests:

| \(n\) | 6 | 7 | 8 | 9 | 10 | 11 | 12 | 13 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| first surviving \(j\) | 615 | 492 | 9392 | 9392 | 11772 | 11772 | 345872 | 11772 |

These are lower bounds beside the genuine alternate routes, not exact first routes. A fixed finite local bank always leaves offset classes (a multiple of all its moduli gives square residue 1); the square-spacing family rules out only selected offsets. To exclude any later prime uniformly, the graph still needs an actual interior Farey edge with the exact dot label, or an equivalent global chord. This cleanly separates the constructive part of the geometry from the open assertion.
