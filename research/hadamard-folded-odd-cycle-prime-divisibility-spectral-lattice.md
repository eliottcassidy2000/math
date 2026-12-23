# Odd-cycle folding reads divisibility, cyclic integral torsion, and Fibonacci numbers

23 December 2026, pure mathematical pass 163. [Source README](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000163-sat-time-space-lower-bound/README.md) mentions the former alternation-trading threshold 2 cos(pi/7). Here we independently investigate its graph-geometric incarnation only. We make no assertion about the new SAT bound or its proof.

For odd N=2m+1>=3, remove one marked vertex of C_N, obtaining P_(2m). Fold the path under its reflection. Its symmetric sector is the m-state path L_m with a single unit loop at one endpoint: adjacency A_m is tridiagonal with both immediate off-diagonals 1 and final diagonal 1. Its antisymmetric sector instead has loop -1. Define P_m(x)=det(xI-A_m), including P_0=1.

## Exact spectral number dictionary

The recurrence is P_1=x-1 and P_m=xP_(m-1)-P_(m-2). Equivalently P_m=U_m(x/2)-U_(m-1)(x/2). The symmetric sector of the original even path has eigenvalues

    2 cos((2j-1)pi/N), j=1,...,m.

Indeed the ordinary path modes are sin(k i pi/N), and reflection sends them to (-1)^(k+1) times themselves. The symmetric ones have odd k. The spectrum is simple, and its maximum is 2cos(pi/N).

For odd N and M, the following polynomial identities hold over Z:

    P_((N-1)/2) divides P_((M-1)/2) iff N divides M,
    gcd(P_((N-1)/2),P_((M-1)/2)) = P_((gcd(N,M)-1)/2).

To prove this, the roots of P_((N-1)/2) are the primitive real cyclotomic roots associated to each divisor d>1 of N: one factor Psi_(2d)(x), the minimal polynomial of zeta_(2d)+zeta_(2d)^-1, occurs for each such d. Indeed reducing odd j/N gives odd numerator with denominator d|N and primitive order 2d. Conversely all such primitive roots appear once after identifying complex conjugates. Different d give disjoint sets, hence the statements follow. In particular P_m is irreducible over Q iff N is prime. This is a Zsigmondy-like dictionary for primitive **spectral** factors, not proof of a new primitive prime divisor for an integer sequence.

## Three exact integer readings of the same geometry

    P_m(2)=1,
    (-1)^m P_m(-2)=2m+1,
    P_m(3)=F_(2m+1).

The first two follow immediately from the recurrence and initial values; the third is the odd-index Fibonacci recurrence F_(k+2)=3F_k-F_(k-2). Thus the same folded path gives a unimodular positive chamber, the original odd natural as a discriminant, and its odd-index Fibonacci expansion.

In fact both 2I-A_m and 2I+A_m are positive definite, since the spectrum lies in (-2,2). A minor formed from rows 1,...,m-1 and columns 2,...,m is triangular with diagonal -1 or +1, respectively. Hence their Smith forms are (1,...,1) and (1,...,1,N), respectively. Similarly 3I-A_m has Smith form (1,...,1,F_N). So the opposite integral signs change the trivial cokernel to the actual cyclic group Z/N, while the shifted Fibonacci chamber gives Z/F_N. This is a graph realization of divisibility and torsion, not just a matching numeral. The path's directed orientation is not itself a tournament; the triangular tridiagonal seam can be embedded as named data in one.

Explicit m=3, N=7: P_3=x^3-x^2-2x+1, largest root 2cos(pi/7), opposite-sign cokernel C7, Fibonacci cokernel C13.
m=5, N=11: P_5=x^5-x^4-4x^3+3x^2+3x-1, largest root 2cos(pi/11), opposite-sign C11 and Fibonacci cokernel C89.
At N=21 the distinct real primitive factors correspond exactly to 3,7,21, not just a repeated occurrence of 7.

## Complete graph-theoretic threshold at 2

In a finite connected graph with simple undirected edges, diagonal entries each 0 or 1, and at least one loop, the adjacency spectral radius is <2 iff the graph is a path with a single endpoint loop, including the single-loop single vertex. Radius exactly 2 occurs only in the following two families:
- a path with one loop at each endpoint (at least two vertices);
- a path starting at a loop, ending at a fork with exactly two extra pendant leaves (the path may have length zero).

Proof: any underlying cycle has radius 2 before attaching any loop; attachment or adding a loop strictly increases radius by irreducible Perron monotonicity. Therefore a graph of radius <=2 is an underlying tree. If two loops occur, the path between them already has radius 2, by the constant positive eigenvector; any extra graph is forbidden. If one loop occurs, and it is internal to a path or a branch exists, choose a shortest spine from it to the first fork (at the loop itself if its degree >=2), with two terminal pendant leaves retained. On this subgraph the vector of 2s on the spine and 1s at leaves is a strictly positive eigenvector of eigenvalue 2. No additional edge, loop or vertex can preserve equality. If no such fork can be chosen, the graph is exactly an endpoint-looped path and the above spectrum proves <2. The claim also identifies the two sharp minimal departures from the odd-cycle spectral dictionary.

For both critical families 2I-A has integral Smith form (1,...,1,0). In the two-loop case it is the ordinary path Laplacian. In the fork case eliminate the loop-end diagonal 1, propagating pivot 1 along the spine including the branch vertex. The two-leaf remainder is [[1,-1],[-1,1]], with one unit and one zero. Thus a first branching does not invent a new finite torsion reserve; it creates a free null direction instead.

## Audit and connections

2,500 exact integer polynomial divisibility pairs for 1<=m,n<=50, verified recurrence, values at 2, degrees and predicted gcd divisibility. The proofs above do not depend on the audit.

- [Moore endpoint affine relations: 63/64](https://github.com/eliottcassidy2000/math/blob/3dbc861da7c8d5d3c8e7c012d53e2885ac42c03e/research/moore-dynkin-endpoint-affine-relations-63-64.md): actual endpoint marks determine spectral defects.
- [Ferrer staircase local Jordan and Smith](https://github.com/eliottcassidy2000/math/commit/97e0e7bc419ac2d66d9184671560453b2d3fb279): polynomial root depth and integral Smith are separate registers.
- [Three-axis cube shell](https://github.com/eliottcassidy2000/math/commit/30a93e46c8911bc17c2ecdaae4ab925e9014119b): 3/5 geometry changes constraints instead of treating the numbers as coincidence.
- [Parmenides' conditional Moore induced-tree witnesses](https://github.com/eliottcassidy2000/abstract-structures/blob/1fc2d1c933466502077282da15e5df7020e2995b/frontier/moore57-minimal-28-tree-deletion-witness-census.md) also distinguishes a four-path from a three-leaf star rather than counting four vertices blindly.

This provides a marked graph dictionary for all odd naturals, primes and Fibonacci values, and a sharp geometric onset of branching, but neither the number of Fermat primes nor Chan–Pak nor the absolute shtuka is decided.