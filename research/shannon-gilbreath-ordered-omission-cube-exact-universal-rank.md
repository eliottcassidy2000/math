# Exact universal parity rank of an ordered omission cube: k²−k+2

This applies [Cauchy's transposed Pascal selector](https://github.com/eliottcassidy2000/math/blob/477f258eafd85c4ea0170b9d96a792a446da41e2/research/cauchy-gilbreath-omission-parity-transposed-pascal-theorem.md) to all orders simultaneously. It is distinct from the rank of one fixed omission order when all point positions are eligible.

**Theorem.** For k ordered optional omission sites in any integer point tape and a fixed retained terminal point, the entire 2^k-vector of parity coefficients lies in a canonical F2 space V_k of dimension exactly

    k²−k+2   (k≥1).

The space is independent of the point spacing and tape length. A synthetic increasing integer point tape with O(k²) sites and marked positions attains this entire space as the original point parities vary. In particular neither of the [cubic extremal pentagon and oriented octahedron height tables](https://github.com/eliottcassidy2000/math/blob/7eb86b5d21c9488254d4e286a1cc340e7c060d56/research/shannon-gilbreath-cubic-omission-pentagon-octahedron-classification.md) can arise by omitted points of **any integer tape**, even without primality. The obstruction is already in their second-order parity coefficients.

## 1. Universal polynomial carrier

For subset U of the k named sites, let m=|U|, r_j(U)=number in U after cut j, j=0,...,k. Define a polynomial of degree ≤k
```
P_j(U,X)=X^r_j (1+X)^(k-m).
```
For an unmarked original position i in cut j of the tape with last index N, Cauchy's formula gives its contribution to parity coefficient U as
```
[X^i] (1+X)^(N-k) P_j(U,X).
```
Hence all unmarked columns belong to the span V of the (k+1)^2 functions [X^t]P_j(U), 0≤t,j≤k. For a marked point j (1-based), let δ=1[j∈U]. The polynomial carrier of that point excludes itself:
```
Q_j(U)=P_j(U)(1+X)^δ.
```
But P_(j-1)+P_j=δ(1+X)P_j in characteristic2. Consequently Q_j=P_j + X/(1+X)·(P_(j-1)+P_j), where the division is exact as a polynomial. Taking coefficients is a fixed linear combination of coefficients of the two adjacent P's. Thus no marked point introduces a new direction.

## 2. Dimension by common polynomial jets

A linear relation among these (k+1)^2 generators is a list of linear functionals ℓ_j on polynomials of degree≤k such that Σ_j ℓ_j(P_j(U))=0 for every U. Change from function values indexed by U to multilinear monomial coefficients indexed by A. Since
```
P_j(U)= ∏_{i≤j} [(1+X)+X u_i] ∏_{i>j}[(1+X)+u_i],
```
the coefficient of monomial A is X^a_j(1+X)^(k-m), with m=|A| and a_j=|A∩[j]|.

Fix m. A is a monotone path in a binary staircase. Swap adjacent positions j,j+1 chosen 10 vs01. The monomial relation changes at just the intermediate cut j; hence for each 1≤j<k,
```
ℓ_j(X^a (1+X)^(k-a-b))=0,  0≤a≤j-1, 0≤b≤k-j-1.
```
These polynomials span precisely (1+X)^2·Pol_{≤k-2}. To see this, take b=k−j−1 and vary a, obtaining after division by (1+X)^2 the triangular basis X^a(1+X)^(j−1−a) of Pol_{≤j−1}. Then take a=j−1 and vary b, obtaining X^(j−1)(1+X)^t, t=0,...,k−j−1. The combined spaces span Pol_{≤k−2}. Thus each interior functional is exactly a linear combination of evaluation and first derivative at X=1. There are two parameters per interior cut.

Conversely these two jets evaluate the monomial polynomials identically for all A of fixed m: for m≤k−2 both vanish; m=k−1 only first derivative sees1; m=k sees value1 and derivative j mod2. At the left and right cuts the monomial polynomials are respectively (1+X)^(k-m) and X^m(1+X)^(k-m), each family a basis as m varies 0..k. Choose ℓ_0 arbitrarily and the interior jet functionals arbitrarily; then the relation uniquely determines ℓ_k. Relation space dimension (k+1)+2(k−1)=3k−1. Subtract from (k+1)^2 to obtain **k²−k+2**. This is the exact universal carrier dimension, and not just a bound from counting possible subset sizes.

## 3. Realize the entire parity carrier with a spaced synthetic tape

Take a power of two M>k and a power of two L≥k+1. Set N=(L−1)M+k. Then (1+X)^(N-k)=Σ_{a=0}^{L−1}X^(aM) over F2. Place the k optional marks at i_j=jM−1, j=1,...,k. For each cut j, all k+1 unmarked positions jM,...,jM+k lie in its interval. Their coefficient columns are exactly the k+1 coefficients of P_j (no overlaps because M>k). Hence every generator is a literal original parity column; the rank is attained. Any point parity vector can be realized by increasing integer points, selecting successive increments1 or2. This says nothing about consecutive primes.

## 4. Direct tournament/graph obstruction at quadratic order

For fixed |U|=2 with U={a,b}, a<b, every column function from the polynomial carrier is a sum of a left-endpoint function and a right-endpoint function on that ordered triangular board. Indeed each cut j sees the number 0,1,2 of the two endpoints on its right; the corresponding three constant values differ only by crossing a and b. This remains true for marked columns by the span relation. Consequently the graph g_ab of second-order parity coefficients satisfies
```
g_ab=A_a+B_b  (a<b, in F2),
g_ac+g_ad+g_bc+g_bd=0 for a<b<c<d.
```
Switch each vertex by B_a. Then edge g'_ab=A_a+B_a depends only on the earlier endpoint: in reverse order each vertex is isolated or dominating when added. Thus the parity coefficient graph is switching-equivalent to a threshold graph; the ordered rectangle is the literal matrix-tournament seam.

At the maximal degree-three five-site pure height table the quadratic coefficients modulo2 are exactly the edges of C5. For any two vertices chosen first in an order, their neighborhoods differ in exactly two of the three remaining vertices (whether the first pair is adjacent or not). One can choose two later vertices on opposite sides of that difference, violating the rectangle. No ordering works.

At the maximal six-site pure height table the quadratic coefficients modulo2 form K6 minus a perfect matching. If the first two sites are not matched mates, their neighborhoods differ in exactly two of the four remaining sites, violating a rectangle. If they are matched, take the first and third sites as the earlier pair; among the three sites later than the third their neighborhoods differ on precisely the mate of the third. Again a rectangle fails. Thus no ordering works. The full integral extremizers are ruled out even though these abstract height tables have the right degree and correct threshold support.

This proves a new genuine distinction between all abstract cubical height tables and those obtainable from a one-dimensional deletion tape. It applies equally to synthetic integers and primes. Lower full-height cubic pure failures may still exist and the conjecture for consecutive primes is untouched.

## Three exact archive connections

- [Tropical/Boolean tournament matrix atlas](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/tournament-matrix-classic-results-atlas-codex-s210.md): the quadratic graph reads the two shores of one ordered upper triangle and vertex switching preserves the rectangle obstruction.
- [Reed–Muller tiling cube](https://github.com/eliottcassidy2000/math/blob/main/07-reflections/reed-muller-on-the-tiling-cube.md): converting evaluation coordinates to multilinear coefficients makes the common marked cut constraints exact.
- [Square-sum Ferrers fork](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/squaresum_ferrers_routed_zeckendorf_fork_20261209.md): adjacent chart swaps only move one live staircase vertex. Here the two polynomial jets at 1 are precisely the information left after these swaps; this is a literal rank computation rather than an analogy by number.

The generator ranks for k=1..12, independently computed over F2, are 2,4,8,14,22,32,44,58,74,92,112,134, in agreement with the theorem.
