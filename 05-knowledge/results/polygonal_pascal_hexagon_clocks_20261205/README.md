# Polygonal Pascal arrays, hexagonal shadows, and two prime clocks

## 1. When Pascal first notices the change

For row n, column k, use j=n-k in the horizontal sum and j=n-2k in the shallow diagonal. The column k=0 is constant 1. For k>=1 the proposed entry is
\[
P_{k+1}(j+1)=1+kj+(k-1){j\choose2}.
\]
Vandermonde expands the old Pascal entry as \({j+k\choose k}=\sum_{i\ge0}{k\choose i}{j\choose i}\). Consequently **the error at each entry is nonnegative** and for k>=1 equals
\[
{k-1\choose2}{j\choose2}+\sum_{i\ge3}{k\choose i}{j\choose i}.
\]
The first nonzero entry is (k,j)=(3,2), precisely \(10\to9\). It is visible at horizontal index 5 and diagonal index 8. Every later horizontal and diagonal sum is strictly below the corresponding Pascal sum: use the contribution from column 3 at all subsequent rows. And the individual shocks at diagonal indices 8,10,12,14 are exact: the square, pentagon, hexagon, heptagon columns start losing 1,3,6,10 at their own first nonzero deficits. Thus the new deficit already has triangular structure.

The ordinary generating functions are
\[
H(z)=\frac1{1-z}+\frac z{(1-z)^3}+\frac{z^3}{(1-z)^5},\qquad
D(z)=\frac1{1-z}+\frac{z^2}{(1-z^2)(1-z)^2}+\frac{z^5}{(1-z^2)^2(1-z)^3}.
\]
For example, sum over j,k with \(z^{j+2k}\) and use \(\sum_{j\ge0}\binom{j+1}{2}z^j=z/(1-z)^3\). Thus \(H_n=1+\binom{n+1}{2}+\binom{n+1}{4}\). The two diagonal polynomials are
\[
6D_{2m}=m^4-3m^3+8m^2+6,\qquad
6D_{2m+1}=m^4-m^3+5m^2+7m+6.
\]
These can be obtained by summing powers of k, or verifying the coefficient generating functions. The Fibonacci match is exactly the eight terms at n=0,...,7, followed by 33,51,76,111,157,218,295,393. Changing just column k from s to s+delta changes H and D by respectively \(\delta z^{k+1}/(1-z)^3\), \(\delta z^{2k+1}/(1-z)^3\). This handles arbitrary finite/specified edits by addition. Using a pentagon or hexagon instead of a square in column 4 breaks the shallow match earlier, at n=7 (22 or 23 in place of 21); the square is the unique polygon choice matching both first entries of the tetrahedral column.

Earlier umbral viewpoint: \({j\choose i}=j^{\underline i}/i!\). Pascal has interactions of unbounded order on these diagonals. A polygonal column truncates to order two in j, and even the i=2 weight falls short for k>=3. This is a change of allowed interactions, not a change of exponential normalization; the row growth really changes from exponential to quartic.

### The special triangular readings

[Luo Ming's theorem](https://www.fq.math.ca/Scanned/27-2/ming.pdf) says the positive triangular Fibonacci numbers are 1,3,21,55. The new diagonal keeps the first three and misses 55: it jumps from 51 to 76 and is increasing after the repeated 1. More strikingly,
\[
(D_1,D_3,D_7,D_{21})=(1,3,21,1596)=\left(\binom22,\binom32,\binom72,\binom{57}2\right),
\qquad H_6=57 .
\]
So the very diagonal that loses Fibonacci's 55 reproduces the comparison budgets for the four Moore degree candidates at these four inputs, with input 21 fed back from \(D_7\). At degree 57, 1,596 is literally the number of unordered pairs of branches at a root; it does not show their matchings can close. A scan through n=1,000,000 found triangular values only at n=0,1,3,7,21,99, with the last two \(T_{56}=1596\), \(T_{1373}=943251\). This is a finite check, not a classification. The two quartic equations \(8D_n+1=\square\) specify the remaining Diophantine problem.

## 2. Which hexagon is meant? Three exact lattice constructions

Write \(T_n=\binom{n+1}{2}\), \(U_n=\binom{n+2}{3}\), \(O_n=n(2n^2+1)/3\), \(C_n=n^3\).
* Ordinary hexagonal numbers are \(P_6(n)=T_{2n-1}\), while the intervening triangular numbers are \(T_{2n}=n(2n+1)\). Ordinary hexagon counts are every other tetrahedral **increment**, not every other tetrahedral number. A fixed Hamiltonian path in an odd tournament of order \(2n+1\) leaves exactly \(T_{2n-1}\) free chords, giving the old odd tournament / hexagon identity.
* Centered hexagonal numbers \(1+3r(r+1)\) count the radius-r hex patch of the triangular lattice, equivalently the hexagonal cells around one tile in the dual honeycomb. They are **also** \(C_{r+1}-C_r\). The equality is a bijection: project the integer triples \(0\le a,b,c\le r\) with \(\max(a,b,c)=r\) to \((a-c,b-c)\). For each pair \((u,v)\) with \(\max(0,u,v)-\min(0,u,v)\le r\), translate \((u,v,0)\) along \((1,1,1)\) until its maximum is r; this gives its unique shell point. The three axes \(u,v,u-v\) give the six sides.
* The octahedral count is realized by the integer points \(|a|+|b|+|c|\le n-1,\ a+b+c\equiv n-1\bmod2\). At fixed c, put \(R=n-1-|c|\); the variables \(a+b,a-b\) range independently in \(-R,-R+2,\ldots,R\). Thus the stack has square sections and \(O_n=n^2+2\sum_{j<n}j^2\).

At **19**, the cube-shell projection and the octahedral projection are both bijections to the same centered hexagon. In the radius-2 octahedral board, two points over the same projection differ by a multiple of \((1,1,1)\), and parity forces it to be even. A nonzero such difference has \(\ell_1\)-length at least 6, too large for two points of \(\ell_1\)-norm at most 2. Their projected spread is at most 2 and both sets have 19 sites. This gives a literal identification of the octahedral board O_3, the last shell of the 3-by-3-by-3 cube, and the patch size in the old Paley-19 and magic-hexagon work. It does not carry the Paley orientation or magic line sums automatically. The total-count equality \(O_n=C_n-C_{n-1}\) occurs only at n=1,3, since three times the difference is \((n-1)(n-3)(2n-1)\).

### Duality and curvature

The triangular and hexagonal plane tilings are dual and the square plane tiling is self-dual. Their common flat condition is \(1/p+1/q=1/2\) for a regular p-gon, q at a vertex. On the sphere the analogous inequality is \(>1/2\): the tetrahedron \(\{3,3\}\) is self-dual, cube \(\{4,3\}\) and octahedron \(\{3,4\}\) are dual, dodecahedron \(\{5,3\}\) and icosahedron \(\{3,5\}\) are dual. One derivation is Euler's formula \(V(1-q/2+q/p)=2\). This is a different duality from selecting odd indices on the triangular number rail. [Coxeter's account](https://www.nzdr.ru/data/media/biblio/kolxoz/M/MPop/Senechal%20M.%20%28ed.%29%20Shaping%20space.%20Exploring%20polyhedra%20in%20nature%2C%20art...%28Springer%2C%202013%29%28ISBN%209780387927138%29%28C%29%28OS%29%29_MPop_.pdf#page=49).

The clean additive grammar is
\[
n^2=T_n+T_{n-1},\quad U_n=\sum_{j=1}^n T_j,\quad O_n=n+4U_{n-1},\quad C_n=n+6U_{n-1}.
\]
For a multiset of row indices set \(p_i=\sum n^i\). Then
\(6\Delta U=\Delta p_3+3\Delta p_2+2\Delta p_1\),
\(3\Delta O=2\Delta p_3+\Delta p_1\), and
\(\Delta C=\Delta p_3\). At fixed sum of indices, keeping cubes fixed necessarily keeps octahedra fixed. To get the existing three-row Pollock edit keeping cubes and tetrahedra fixed with octahedral gain +2, the row moments must change by exactly \((\Delta p_1,\Delta p_2,\Delta p_3)=(6,-4,0)\). The earlier \((132,133,6)\to(124,140,13)\) edit does just that. This is a concrete guard for searches, not a proof of complete additive coverage.

## 3. The signed golden return versus the rational three-cycle

The map \(f(a)=(a^2-29)/4\) cycles the signed progression \(-7\to5\to-1\to-7\). It is the numerator-coordinate form of \(x^2-29/16\). The one-lap map \(G=f^3\) has the same derivative \(\lambda=35/8\) at each point. Thus mod 5 the orbit is attracting (derivative is 0; every point in its residue balls converges to it modulo higher powers), while mod 11 the derivative is 3, of order 5. The golden \(Q^{10}\) phase had instead been \(-1\) mod 5 and \(+1\) mod 11. The analogy is the need to separate level, return and response, not equality of the two clocks.

In fact the mod-11 period lifting is exact. For a cycle point r and \(a=v_{11}(x-r)\ge1\), \(G^5\) displaces x by valuation exactly \(a+1\). Indeed \(\lambda^5\equiv89=1+8\cdot11\bmod121\). The quadratic coefficient of \(G^5\) at r is divisible by 11, since for quadratic coefficient B of G it equals \(B\lambda^4(1+\lambda+\lambda^2+\lambda^3+\lambda^4)\); cubic and higher terms have valuation at least 3a. Thus the linear displacement dominates. For \(h=G^5\) and then its powers \(h^{11^j}\), each power by 11 increases displacement valuation by one: for displacement d of valuation \(v\ge2\), the Taylor remainder is 0 mod \(11^{v+2}\); the linearized sum \(1+h'(x)+\cdots+h'(x)^{10}\) is 11 mod 121. Powers prime to 11 preserve the valuation by the same argument. Any return under G mod \(11^e\) for \(a<e\) must first be a multiple of 5, because \(3^j-1\) is a unit for \(5\nmid j\). Therefore modulo \(11^e\) the exact period under f is \(3\) if \(a\ge e\), and \(15\cdot11^{\max(0,e-a-1)}\) if \(1\le a<e\). Distinct residues of the three cycle points guarantee the leading factor 3. This gives actual 3,15,165 clocks at the first three depths where they can occur, not an assumption of uniform phase after a projective return.

Prior repo legs: [golden signed quarter-turn and Fibonacci frieze](https://github.com/eliottcassidy2000/math/tree/b2994b3547d5d9f3a986929c1c9f34a9d2e7ee43/05-knowledge/results/signed_golden_frieze_cover_20261205), [odd tournament / hexagonal rail and Lucas packing](https://github.com/eliottcassidy2000/math/blob/e57a1ffdf2b2f9d544cca103e455592807c4cbf2/05-knowledge/results/hexagonal_moore_cycle_axes_20261201/README.md), [21's two primitive triangles and interlaced rails](https://github.com/eliottcassidy2000/math/commit/c01b515cd3ba067b58de2163c9a034a6ba036dc6), [mirror tournament umbral limit](https://github.com/eliottcassidy2000/math/commit/317040959f413ba57597395ebd42b502c9602bf4), [prime-power return obstruction](https://github.com/eliottcassidy2000/math/commit/ff960acfd93c4b308ce165b65e929ab14c2413ac).
