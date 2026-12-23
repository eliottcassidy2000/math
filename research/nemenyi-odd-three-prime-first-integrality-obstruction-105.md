# Gray-binary harmonic integrality breaks at the first all-odd three-prime clock, 105

The [2qr gray-binary zero-gap theorem](https://github.com/eliottcassidy2000/math/commit/e5b0d99500e2f544cafbc1398e04d118a4ef2205) actually says more: its entire rational gray feasible polytope is the convex hull of its binary masks. Round row and column potentials by a common θ, then at cells with new difference zero select (1,1) with probability min(A0,A1)/(1−|d|) (zero-difference event has probability 1−|d|). Nonzero difference forces the unique binary sheet pair. The expected sheet values recover A0,A1 exactly, preserving every forced-one cell; a shared extra uniform variable suffices for the conditional selections. Since the phase and second-variable thresholds are finite, this is a finite convex mixture. The analogous two-prime additive polytope is also integral: every A=u+v lies in [0,1] with combined spread ≤1, so common-phase floor rounding of u and −v preserves the allowed range and expectations.

The first clock with three distinct odd primes, N=3·5·7=105, breaks this integrality. Here is an exact half-integral vertex, displayed as three 5×7 sheets of *twice* the entries (0,1,2 denote 0,1/2,1):

```
2120220
0100122
1221122
1211001
0222120

2020220
0000122
0010011
2222112
0122120

2020110
0000012
1121012
2222002
0122010
```

There are 41 ones, 36 zeros, 28 half cells. By the rational CRT basis of the three cyclotomic fields, primitive harmonic blindness is exactly vanishing of every anchored third mixed difference (i vs 0, j vs 0, k vs 0). Indeed after eliminating the final root of each prime via the sum of all roots, the coefficient is the corresponding mixed difference, and the anchored-at-zero version is equivalent by changing bases. The displayed mask satisfies all (3−1)(5−1)(7−1)=48 equations exactly, verified on the integer-scaled entries.

**Vertex certificate.** Flatten indices (i,j,k) in row-major order, start at zero. The 28 half-cell columns are
`[1,8,11,14,17,18,21,23,24,27,32,46,51,54,55,60,61,64,67,74,75,82,84,85,87,89,99,103]`.
In the matrix of anchored mixed differences use rows indexed by (i=1..2,j=1..4,k=1..6) in lexicographic order, coefficient (−1)^(a+b+c) on (a i,b j,c k) for a,b,c∈{0,1}. Restrict to the above columns and the following 28 rows in this order:
`[0,6,3,7,8,9,12,13,14,17,21,27,15,10,11,16,18,31,45,33,28,34,30,32,39,40,42,46]`.
Their determinant is −2 by exact fraction-free elimination (also 99 mod101). Thus any vector satisfying all equations and agreeing on the 77 fixed 0/1 coordinates is uniquely the displayed half-integral vector. This proves it is a true vertex; it is not in the convex hull of binary harmonic masks.

**Forced-cell weighted gap.** Force the 41 ones. Charge weight 1 on each of the 36 zero locations and weight 0 on all other cells. Rational gray optimum is 0, attained by the witness. Every binary feasible mask must switch on at least one costly zero, because otherwise the 77 fixed coordinates would uniquely force the 28 half cells. Binary feasibility is automatic by taking all ones. Hence binary optimum ≥1. If strictly positive weights are wanted, add ε<1/105 to every cell; gray cost increases by at most 105ε<1 while binary cost remains ≥1. This is a real weighted forced-mask integrality gap, not just an LP relaxation artifact.

For any clock with exactly these three primes and extra powers, residue slicing carries the obstruction to one fiber. The special role of 2 is genuine: it reduces the third mixed-difference relation to a single additive sheet difference, enabling common phase rounding. Three odd layers already defeat it. We do not claim a classification of four-prime clocks or general arbitrary real Fourier coefficients.

Discovery: random integer linear objectives on the exact anchored-mixed-difference cube produced this witness at trial26 for 3×5×7, followed by exact integer mixed-difference and determinant verification. Trial search was heuristic; the displayed 28×28 certificate is the proof.

Roots: 105-wheel prime-gap seams from the Gilbreath H+2/H+3 work, the 3→5 odd-prime/three-child transition, and the 2×2 partitioned tournament metagraph tiling versus full tensor. The example turns the peer spectral observation problem into an explicit arithmetic integrality obstruction, not a prime conjecture solution.
