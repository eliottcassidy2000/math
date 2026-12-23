# 047: Exact tournament switch-class triangle variance and optimal spectral rigidity

Scope: [000047-key-agreement-from-any-code](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000047-key-agreement-from-any-code) is cryptographic; manifest only inspected. Independent tournament combinatorics and graph harmonic analysis. Connects [046](https://github.com/eliottcassidy2000/math/commit/e2d15044853fbed9c2adea271ba7621e2865ca5e) to actual switch-class triangle counts.

Let A be the real skew ±1 adjacency of a tournament, zero diagonal, and s uniformly random vertex signs. Switch by reversing precisely the opposite-sign cut, giving diag(s) A diag(s). Let C(s) be number of oriented cyclic triangles. Then
C(s)=n(n²−1)/24−||As||²/8,
E C(s)=C(n,3)/4,
Var C(s)=(1/16)Σ_{i<j}((A^T A)_{ij})².
The mean is identical for every tournament switch class, while variance exactly reads its off-diagonal Gram energy.

## Proof
The outdegree of switched vertex i is (n−1+s_i(As)_i)/2. Every transitive triple has a unique source, so its count is sum_i binom(d_i,2). Subtract from binom(n,3), use Σ_i s_i(As)_i=0 by skew symmetry, and obtain the first formula. Expand ||As||²=tr(A^TA)+2Σ_{i<j}(A^TA)_{ij}s_i s_j. Distinct pair signs are orthogonal in the fair product measure. Since tr=n(n−1), mean and variance follow. This is an exact quadratic harmonic decomposition, not an independent triangle model.

## Sharp rigidity, all orders
If n is odd, (A^TA)_{ij} is a sum of n−2 signs, an odd integer; hence variance≥C(n,2)/16. Equality holds precisely for tournament switch classes containing a doubly regular tournament (including n=1 as a degenerate case). To prove necessity, equality makes every off-diagonal Gram entry ±1. Set B=nI−A^TA, real symmetric with every entry ±1, trace n and Frobenius norm n. Odd skew A is singular, so B has eigenvalue n. The remaining squared eigenvalues must vanish, hence B=vv^T for v∈{±1}^n. Switching by v makes the Gram nI−J, and the switched skew matrix kills 1. Thus its scores are uniform and any two vertices have constant common out-neighbor count (n−3)/4, obtained by expanding the two signed-row dot product and regularity. This is the doubly regular condition. Conversely that Gram attains the bound. Thus for n≡1 mod4, n>1, the arithmetic bound cannot be attained (common-neighbor count not integral); n≡3 mod4 Paley examples attain at odd prime powers.

For even n, Var=0 iff A^TA=(n−1)I, precisely a skew conference matrix. Equivalently I+A is a skew Hadamard matrix. For n>2 this requires n divisible by4. Whenever such a matrix exists, ALL cut switches have exactly binom(n,3)/4 cyclic triangles. At n4 this is exactly one triangle for all eight labeled switch states in the conference class. No claim that arbitrary n supports a skew conference matrix.

## Arithmetic sign-bank transfer
For the reciprocal-field signs from 046, the switched triangle distribution tends to the fair-cut law for each fixed tournament; mean and variance approach these explicit values. The discrepancy is at most range(C) times TV for the mean, and at most 3 range(C)^2 times TV for variance by translating C to a nonnegative variable in [0,range]. Exact topological cycle constraints survive at every field size. Thus the fair-bit control does not erase the Gram distinction.

## Dictionary
This links the user's 1,1,1,5 tetrahedral tiling census, old doubly regular Paley trace rows, and parity-cut harmonic analysis. The peer's score-facet and extremal pairing work tracks named score structure; this variance formula identifies exactly when the entire switched family forgets the triangle count. It offers a rigorous metagraph metric, but is not the original metagraph fibre definition or a proof of Chan–Pak, Moore-57 or Gilbreath.
