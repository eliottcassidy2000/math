# Keep the ports: relational Gram matrices, the four-vertex circuit, and Pell families

The working definition is a port-indexed response: keep the oriented ends of a route and its signed transport before you take traces, squash counts, or forget global phase. It makes a concrete distinction between the second moment of raw edges and the second moment **after paths can be composed**.

## Tournament circuit

Let \(a_{ij}=-a_{ji}\in\{\pm1\}\) be a tournament, and let a cut be vertex signs \(s_i\), acting by \(a_{ij}\mapsto s_i a_{ij}s_j\). A path probe is not a Hamiltonian path indicator. For any ordered simple route \(P:u\to v\) in the underlying complete graph, take the signed transfer \(\tau_P(s)=s_us_v\prod_{ij\in P}a_{ij}\). It composes by multiplication on concatenation (allowing walks for this composition law). Under uniform cuts, the Gram kernel of two paths is zero unless their unordered endpoint pairs match; within a block it is the signed outer product of the route phases. In particular, comparing \(i\to k\) with \(i\to j\to k\) reads a triangle, even though ordinary raw-edge second moments are blind: distinct unoriented edges give orthogonal Walsh characters. A shared endpoint pair is the correct index, not the length of the route.

Root at \(o\) and switch to make all root edges outward. A marked root triangle phase then recovers each non-root arc (a fixed sign depends on which way the triangle was closed). The reconstruction is exact up to switching; retaining the root star of the original board fixes the switch. If only **even** circuits may be measured, there is an exact alternative: the 4-cycle \(o,i,j,k,o\) reads the product of two adjacent non-root bits up to a known sign. The line graph of the complete non-root graph is connected for \(n\ge4\), so its spanning-tree comparisons recover all those bits up to simultaneous sign, exactly the lost converse ambiguity. A single odd circuit removes this last bit. This is a small, linear-size-in-the-number-of-chords selector in contrast to grouping Hamiltonian paths by unmarked totals. The conventional [oriented two-graph model](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v7i1r38/pdf/) also encodes switching by triangle signs; the circuit formulation identifies the types of compositional second moments and their exact even-only ambiguity.

### The four-card obstruction

On four vertices the six arcs make three disjoint pairing channels \(a_{12}a_{34},-a_{13}a_{24},a_{14}a_{23}\). All have the **same** cut multiplier. Their three relative products are signed 4-cycle phases, with just two independent bits. Their signed sum is the Pfaffian; its magnitude is 1 or 3. The 24 vertex orders can also be read as three unoriented 4-cycles with eight traversals each (four starts and two directions); there are 12 directed versions of the six individual arc probes. These are different levels of the same four-port board, not divisible counts asserted to be equal.

Compare with real arithmetic labels \(i<j\): \(b_{ij}=j-i\) is the 2-by-2 minor of the two-column array \((1,i)\), so obeys the Plücker relation \(b_{12}b_{34}-b_{13}b_{24}+b_{14}b_{23}=0\). For the six unit signs this cannot be zero. If one retains the signs but allows arbitrary positive magnitudes, the following is exact: a tournament is representable as signs of 2-by-2 minors of real planar vectors iff every four-card containing a fixed root has unit-sign Pfaffian magnitude 1. To see this, put the root star outward. On each four-card the three signed Pfaffian channels are exactly the oriented cycle tests on the other three vertices, up to common sign. They all agree precisely on a cyclic triangle. In a rank-two realization, the root determines an open half-plane after switching, and the order of slopes of the other vectors is transitive. Conversely a transitive rooted normalization is realized by the vectors \((1,x_i)\) with distinct increasingly ordered \(x_i\); switch the vectors back. Thus there is a precise 2D obstruction, rather than a blanket claim that tournaments are planar.

There is also a Hamilton-path consequence on this exact four-card. The variance of the Hamilton-path count over its eight switches is \((9-\mathrm{Pf}^2)/2\). In the magnitude-one class, the rooted normalization is transitive, and its cut-mask list (root 0, low bits 1,2,3) is \(1,5,5,5,1,5,1,1\). In the magnitude-three class, the root is a source over a cyclic triangle; all eight cuts have three paths. To replay either list, test each of the 24 permutations against its three consecutive signs. Both classes have mean three. This is local and does not claim that a global Pfaffian or total variance decides the Chan–Pak spectrum.

## Arithmetic circuit: the exact identity and an infinite interval family

For a consecutive run of \(r\) points, the Gram determinant of \((1,\ldots,1)\) and \((0,\ldots,r-1)\) is
\[
D_r=\sum_{i<j}(j-i)^2=\frac{r^2(r^2-1)}{12}
 =\binom{r+1}{3}+2\binom{r+1}{4}.
\]
The last formula counts a pair of endpoints and two positions in its half-open gap: write the square of its length as two times the number of pairs of distinct gap slots plus the number of single slots, or sum the two resulting binomial terms by Vandermonde. Counting all directed pairs puts \(6\) in the denominator instead of \(12\); expansion of the quartet term gives \(24=4!\), as in the [previous parity-chord calculation](https://github.com/eliottcassidy2000/math/blob/445b3d949a13e7c092531eb8a5328a7ee2fa3b56/05-knowledge/results/consecutive_power_pivots_pell_matchings_and_parity_chords_20261209.md). The same scalar is the determinant of a pair-response with diagonals \(p^2,q^2\) and mutual term \(V\); this equality of determinants does not identify the marked matrices.

For the consecutive equal-square problem, put \(p=k,\ q=k+r\), and take the blocks \([n-r+1,n+k]\) and \([n+k+1,n+2k]\). Pair off the last \(k\) elements of the longer block with the shorter one. If \(z=n-(r-1)/2\), the remaining \(r\) terms have square sum \(r z^2+r(r^2-1)/12\) and the paired differences add to \(k^2(2z+r+2k)\). Completing the square gives the user's identity with \(V=rz-k^2\). This is the \(j=0\) discriminant of [Gurvich–Naumova, §8.6](https://arxiv.org/html/2508.06598v4#S8.SS6). The factor test for \(r>1\) is exact: positive divisors \(A_0B_0=D_r\) give \(pq=(A_0+B_0)/2\), \(V=\pm(B_0-A_0)/2\), and the lift requires \(pq=k(k+r)\), correct integral midpoint, and positive start if required. This is why a local square test alone is not a recipe.

Now prescribe **any positive integral slope** \(k=ar\), put \(A=a(a+1)\), \(B=12A^2-1\), and set \(V=ru\). The equation becomes \(12u^2-Br^2=1\). The seed \((u,r)=(A,1)\) grows by
\[
u'=Cu+2ABr,\qquad r'=24Au+Cr,\qquad C=24A^2-1.
\]
It is multiplication by \(C+4A\sqrt{3B}\), a norm-one unit on \(6u+r\sqrt{3B}\). The recurrence keeps \(r\) odd and strictly grows it. The positive lift \(n=(r-1)/2+a^2r+u\) is integral and supplies valid positive intervals for every step. For \(a=1\) the first nontrivial \((u,r)\) is \((378,191)\), giving \(474^2+\cdots+855^2=856^2+\cdots+1046^2=173321231\). More generally the first excess is \(48A^2-1\). The reciprocal transfer eigenvalues give the same trace recurrence on either coordinate: \(x_{j+2}=2C x_{j+1}-x_j\). This is an explicit infinite family on each such slope, not a classification of all intervals.

## Reciprocity as a local port test

For an odd prime \(\ell>3\) dividing \(pq\) but not \(r(r^2-1)\), the identity asks that \(-D_r\) be a square mod \(\ell\). In characters it reads
\[
1=\left(\frac{-3}{\ell}\right)\left(\frac{r-1}{\ell}\right)\left(\frac{r+1}{\ell}\right)
=\left(\frac{\ell}{3}\right)\left(\frac{r-1}{\ell}\right)\left(\frac{r+1}{\ell}\right).
\]
This separates the two named neighbors of \(r\) and the sign channel at \(3\). One failed port obstructs any integral lift. For example \(\ell=5,r\equiv\pm2\bmod5\) makes the right side the character of \(-9\), which is \(+1\) there; for \(\ell=7,r\equiv\pm2\bmod7\) it makes the character of \(-9\) equal to \(-1\). Thus excess \(r\equiv\pm2\bmod7\) forbids \(7\mid k(k+r)\). Primes dividing the determinant need valuation tests instead, particularly 2 and 3. For directions outside this Pell family, a compatible set of local signs is not an integer lift or an equivalence with a number-theoretic conjecture.
