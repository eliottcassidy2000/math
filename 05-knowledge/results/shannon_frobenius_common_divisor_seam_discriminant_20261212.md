# Closed discriminants for common-divisor Frobenius seams

Let the two degree generators be A=ga and B=gb, where g>1 and gcd(a,b)=1, with A≤B and neither generator dividing the other. Start with the lcm-tree graph, i.e. the g copies of K_(a,b) given by equal residues mod g. On the A-side add the orbit of unoriented edges {j,j+k} with gcd(k,g)=1, and require A/gcd(k,A)≥3 so that the orbit has A edges and no inverted edge. Simultaneous increments define Frobenius. These are cycle-minimizing examples of the [general degree-bank theorem](https://github.com/eliottcassidy2000/math/commit/369ff620201683ee2b2cf8a7d4b836a062ea557e). This extends [Euler's {6,9} two-offset calculation](https://github.com/eliottcassidy2000/each-problem/commit/8c3897384c9c20e249a7f6ddae530d8096d17f87).

Let d=gcd(k,A) and define S_j(b)=2(T_j(1+b/2)−1), where T_j is the first Chebyshev polynomial. Then the determinant of the unweighted cycle pairing on integral H₁ is
```
g · a^(B−1) · S_(A/d)(b)^d / S_g(b).
```
It is strictly decreasing as a function of the admissible divisor d. Thus the determinant distinguishes **exactly the gcd classes of the seam offset** in this family, even though their rational Frobenius polynomial is identical. This does not assert that the determinant alone identifies all Frobenius-equivariant polarized isomorphisms inside one gcd class.

## Fourier blocks and the tree determinant

By the matrix-tree theorem the Gram determinant of the integral cycle lattice with the standard edge inner product is the number of spanning trees. Fourier-diagonalize the translation on each side. Characters common to both sides have order dividing g. Using orthonormal Fourier vectors, each common frequency r mod g gives a 2×2 Laplacian block, with diagonal b+μ_r and a and cross term −√(ab), where μ_r=2−2cos(2π k r/g). Its determinant is a μ_r. At the zero frequency the eigenvalues are 0 and a+b. Since gcd(k,g)=1, the product of the nonzero μ_r is g². Outside the common frequencies the B-side eigenvalue is a, while an A-side frequency j with a∤j gives b+2−2cos(2π kj/A). Dividing the product of the nonzero Laplacian eigenvalues by A+B=g(a+b) gives
```
g · a^(B−1) · product_(0≤j<A, a∤j) (b+2−2cos(2π kj/A)).
```
The full product repeats each (A/d)-th root of unity d times; the excluded common product has one copy of each g-th root. The Chebyshev factor identity now gives the displayed quotient. All steps concern a real spectrum and an integer Gram determinant; Frobenius acts by permuting the integral oriented chains.

## Strictness, and what is or is not remembered

Let ρ>1 satisfy ρ+ρ^(-1)=b+2. The numerator factor is ρ^A(1−ρ^(−A/d))^(2d), which strictly decreases as d increases because both the base decreases in (0,1) and the exponent increases. The denominator is independent of the offset. An unmarked graph isomorphism within one gcd class can be given by multiplication by a unit modulo A carrying k to k', and by a unit modulo B with the same reduction modulo g on the second side. It need not commute with Frobenius. Thus the formula gives a complete invariant for the *determinant* and a precise obstruction to forgetting that seam mark while retaining the polarized Frobenius lattice.

For A=6,B=9, one obtains 86,016 at k=1 and 82,944 at k=2. Among the admissible offsets for A=12,B=15, the divisors 1,2,4 give three distinct determinants, rather than just a single exceptional pair. This is a result about the standard graph-cycle pairing in the finite local model, not a global arithmetic polarization.

## Any prescribed prime ≥5 can appear only in the seam polarization

Take A=6 and B=3b with b≥3 odd. The two offsets k=1 and k=2 have respective determinants
```
3·2^(3b−1) (b+1)²(b+4),
3·2^(3b−1) (b+3)² b.
```
These are the three non-common modes on the six-side: their Laplacian cycle terms are (1,4,1) and (3,0,3). Fix any finite collection of primes ℓ≥5 and choose any desired nonnegative valuations e_ℓ. When e_ℓ>0, choose b+4 of valuation e_ℓ; the remaining factors of both expressions are ℓ-units, and so are both generators 6 and 3b. When e_ℓ=0, choose b mod ℓ outside {0,−1,−3,−4}, which is possible for every ℓ≥5. These requirements and b odd assemble by ordinary CRT, with b as large as needed. Thus one can prescribe arbitrary local determinant valuations in the first seam while all the same primes are absent from the second seam and both read degrees. The bank, cycle count, and rational graph Frobenius polynomial agree within every such pair. The construction does not claim that unspecified primes are absent.

## The gcd is also detectable without the polarization

[Kaczynski's modulo-three calculation for {6,9}](https://github.com/eliottcassidy2000/math/commit/a2c3c7c65edd5b9442956b8a4bd8aa9ae6dcc2d4) has a general, uniform exponent. Since the read degrees are incomparable, b=B/g>1; choose any prime ℓ|b. Then
```
dim ker(F^A−1 on H₁(G,F_ℓ)) = A − g + gcd(k,A).
```
Indeed F^A fixes all A-side vertices and seam edges, and it has g orbits of length b on the B-side. It has A orbits of length b on the cross edges. In a cyclic permutation module the invariant vectors are orbit sums even in modular characteristic. The boundary of each cross-edge orbit sum is one of the B-side orbit sums minus b times its single A-side vertex. Modulo ℓ it therefore spans only the B-side direction, giving exactly g independent boundary columns. The A seam-edge boundaries are differences on A cyclic ports connected by step k, so their incidence rank is A−gcd(k,A) over every field. The two spans are on disjoint sides. The invariant edge module has dimension 2A; subtracting those ranks gives the claimed fixed-cycle dimension. This does not require exactness of the invariants functor: H₁ is literally the kernel of the boundary map and there are no graph 2-boundaries.

Thus distinct admissible gcd classes already differ as unpolarized integral Frobenius modules. This modular test uses a prime dividing the relative orbit length b; it is separate from programming polarization primes absent from *both* reading degrees.
