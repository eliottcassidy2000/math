# The eighth wedge, the curvature wall, and the five-slot cubic surface

The common move is to choose a quotient but keep the extra data that the inverse needs. For the even/odd Collatz table it is the address and sign; for matrix multiplication it is the ordered orientation; for Fermat primality it is the multiplicity on one circumference; for Pollock it is the signed cubic residual plus the absolute height. These are precise connections, not implications between the open problems.

## 1. An exact circle reformulation of a sixth Fermat prime

Let F_j=2^(2^j)+1, j>=1, and take the open Gaussian eighth wedge 0<a<b. Then
\[
\#\{(a,b): 0<a<b,\ (a,b)=1,\ a^2+b^2=F_j\}
=\frac12\#\{u\bmod F_j:u^2=-1\}=2^{\omega(F_j)-1}.
\]
Here (a,b) denotes gcd. To prove it, any prime p dividing F_j has ord_p(2)=2^(j+1), so p=1 mod 4. In the Gaussian integers, a primitive representation assigns each full prime-power packet to exactly one of the conjugate Gaussian primes. Unit and conjugation orbits have eight elements, since neither axis nor diagonal can occur. Alternatively the wedge gives one root up to sign by u=a/b modulo F_j, with b invertible; each root defines the index-F_j ideal (F_j,i-u), whose Gaussian generator gives the corresponding orbit. No F_j is a proper prime power: if F_j=p^e for e>1, then for an odd prime divisor d of e the geometric sum (p^e-1)/(p^(e/d)-1) is odd and >1, whereas p^e-1 is a power of 2. For even e, factor p^e-1 as (p^(e/2)-1)(p^(e/2)+1); the only positive powers of two differing by two are 2 and 4, forcing F_j=9, not a Fermat number.

Thus ruling out any further Fermat prime is **exactly** finding a second primitive eighth-wedge point at every radius sqrt(F_j), j>=5. The point (1,2^(2^(j-1))) is forced. At j=5 the second is (20449,62264); the exchange comes from 641=4^2+25^2 and 6700417=409^2+2556^2:
\[
(4+25i)(409+2556i)=-62264+20449i,\quad
(4+25i)(409-2556i)=65536+i.
\]
Counting the full disk to high accuracy does not supply the second point at a prescribed radius. Even an optimal-scale Gauss circle discrepancy bound is much larger than a single orbit's contribution at these large radii. A target-dependent Gaussian split, not just equidistribution or averaging, is needed. No fixed finite list of divisor primes can do it: the Fermat numbers are pairwise coprime. See [Brent–van der Poorten–te Riele on Fermat factorization](https://maths-people.anu.edu.au/brent/pd/rpb161tr.pdf) and [recent work on the Gauss circle error](https://arxiv.org/abs/2305.03549).

In the modular multiplication table, the same root test is the signed diagonal equality a^2=-b^2, but lifting it to the exact positive height F_j is an additional constraint; the Gaussian ideal provides that lift. This is distinct from the [signed Collatz wedge](../micro_macro_descent_atlas_20261205/THE-EIGHTH-WEDGE-AND-THE-CUBIC-COLLATZ-COORDINATE.md). In that wedge a marked modulus m=4n+epsilon provides the complementary central values n and 3n+epsilon from 4^(-1) mod m, which reads one signed shortcut with its branch bit, not a square root of -1. Its k(k+1)/2 cells, k=(m-1)/2, index exactly the free chords of a fixed Hamilton path on k+2 vertices. This is an address bijection, not a map preserving multiplication or paths. In the lattice-disk wedge the diagonal and axis have stabilizers: if W(R) counts 0<a<b in the disk, the exact full count is 1+8W(R)+4 floor(R)+4 floor(R/sqrt(2)). Dropping the walls changes the error by order R.

## 2. The triangle tensor and its lost orientation

Put three marked groups I,J,K on a tournament. Give each intergroup pair a Boolean variable indicating the forward cyclic direction I->J->K->I. The count of **forward** cyclic triangles is exactly
\[
\sum_{ijk} x_{ij}y_{jk}z_{ki}=\operatorname{tr}(XYZ).
\]
Every such Boolean assignment is physically a tournament with arbitrary inside-group arcs. With formal weights this is the matrix multiplication trilinear form. If both cyclic orientations are counted without a mark, each triple contributes
\[
xyz+(1-x)(1-y)(1-z)=1-x-y-z+xy+yz+zx.
\]
Thus the third mixed finite difference vanishes identically. A proper converse-invariant three-group triangle count cannot serve as this trilinear decoder without more information. This is an exact instance of the same distinction as the archival path/port computations: two marked readings need not be replaceable by a single merged invariant.

The [matrix multiplication upper-bound paper's profile](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/build/paper.tex) derives 4/3 from concavity and shifted tripling of a two-input profile, not from the number of cells in a triangular grid. The [matching-exponent paper](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/build/intro.tex) describes 9/4 as the perimeter 6 divided by the rate 8/3 at a unit tripod. The marked triangle above explains where the three wires come from in tournament language, not why Hamiltonian counts inherit that complexity exponent.

## 3. What curvature actually rules out

For uniform regular p-gons at valence q, the combinatorial curvature per vertex is 1-q/2+q/p. Its sign is the sign of 4-(p-2)(q-2). The five spherical pairs form 1+2+2 under duality: (3,3), (3,4)/(4,3), (3,5)/(5,3). Zero curvature gives exactly (3,6), (4,4), (6,3): triangular, square, and hexagonal tessellations. The other pairs have negative curvature in the regular hyperbolic model. The flat-to-spherical map here means crossing the curvature-zero wall in the (p,q) classification, not that a plane tiling is globally isometric to a sphere.

Compare the [prior five-to-six ledger](../five_to_six_frey_ferrers_20261207/README.md). This inequality rules out a sixth regular convex solid outright. It cannot rule out the primality of F_j: constructibility already gives a Euclidean regular F_j-gon if F_j is prime, and Gauss–Wantzel does not require positive curvature. Nor does it tell how closely cubics approximate one target. Pollock's numbers count solid layers, not new regular tiling symbols.

## 4. Positive local repair for Pollock, and a five-slot obstruction worth keeping

Use f(x)=(x^3-x)/6 for tetrahedrals (shift index by one), and g(x)=(2x^3+x)/3 for octahedrals. For the half-integer center m+1/2 let M=2m+1, and Delta(t)=t(t+1)/2. Direct expansion gives
\[
f(m-t)+f(m+1+t)=f(m)+f(m+1)+M\Delta(t)
\]
and the same formula for g with 4M in place of M. The odd terms cancel around the center. By Gauss's [three triangular numbers theorem](https://arxiv.org/abs/0903.3026), three such pairs realize the **whole exact progression** from the base through k=Delta(m), with step M (or 4M). Every triangular index t is at most m since it contributes at most k; all octahedral indices are nonnegative. The analogous tetrahedral range can be reduced to Delta(m-1) to keep x>=1. For seven octahedrals even the residue is programmable: take M=3^h, h>=1, use the seventh value g(3u)=18u^3+u. This is a permutation mod 4M: mod 2 and 3 it is the identity and its derivative is a unit for both primes, hence digit lifting and CRT apply. Each residue has its own explicitly selected baseline
\[
B_r=3(g(m)+g(m+1))+g(3u_r)
\]
and all B_r+4Mk for 0<=k<=Delta(m) occur. They need not overlap at a prescribed large integer. The six-term base is order M^3 and the seventh can also shift it by order M^3; the modulus alone does not settle the absolute height.

For **five** tetrahedrals at integer center C, ask that both the sum and the sum of cubes of the five deviations vanish. Exact cancellation gives
\[
\sum_i f(C+d_i)=5f(C)+C\left(\frac12\sum_i d_i^2\right),\qquad C+d_i\ge1.
\]
The projective choices are precisely the [Clebsch diagonal cubic surface](https://perso.imj-prg.fr/wp-content/uploads/debarre-pub/CIMPA2015i.pdf#page=27). Its 15 rational lines are the paired offsets (u,-u,v,-v,0) and permutations. Their labels are exactly the 15 edges of the Petersen graph KG(5,2): an edge pairs two disjoint arcs of the five-label complete graph, leaving the fifth label unpaired. At each choice of omitted label there are three matchings, the 3-from-4 pattern. The other 12 lines are defined over the golden field Q(sqrt(5)), not rational straight-line repairs. The pentagonal source is literal: on a fixed cyclic order, each real Fourier plane of frequencies ±1 or ±2 has vanishing linear and cubic sums (no sum of three of its frequencies is 0 mod 5). The two planes are interchanged by Galois on their real quadratic coefficients and give two of the golden lines.

Rational points off the paired lines really help: (-9,-5,-1,7,8) has vanishing linear and cubic sums and half-square sum 110. It repairs 110Ct^2 for all t>=1 and C>=9t+1, something impossible with two symmetric integer pairs because 110t^2 has an odd valuation at 11. But the balanced rule is not universal: k=3 demands sum of squares six. With five integer positions the only absolute pattern is (2,1,1,0,0); zero sum forces the two units opposite to the 2, and the cube sum is then +/-6. The next move should allow an explicit nonzero cubic residual or change the center; more paired charts cannot repair k=3. For example with sum d_i=0 but unrestricted cube sum the exact correction is C*(sum d_i^2)/2+(sum d_i^3)/6, and this adds an adjustable signed term. At k=3 the pattern just excluded produces the physical pair 3C±1 and fits C>=3. This is a ±1 carry in the absolute count within this family; it does not imply universal coverage.

The classical 9-cube bound is established. [Basak–Dong–Saettone–Zaharescu](https://doi.org/10.1093/imrn/rnaf180) proved the 13-icosahedral and 21-dodecahedral statements. [Brady](https://arxiv.org/abs/1509.04316) gives seven octahedrals above exp(10^7); the complete five-tetrahedral and seven-octahedral statements are not proved here. The [archive's Pollock pair selectors](../pollock_erdos50_20261207/PAIR-SELECTORS.md) show the complementary boundary: two positive summands can hit every residue locally even though exact prime-power landing is very sparse. The progression and the cubic surface above give ways to vary the actual source without confusing modular coverage with the absolute conjectures.

Replay: node verify.cjs. The replay checks small identities and the explicit F5 witness; the displayed arguments give all-order scope.
