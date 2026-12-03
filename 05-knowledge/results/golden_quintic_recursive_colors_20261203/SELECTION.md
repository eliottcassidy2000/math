# A characteristic test that returns all three numbers

**PROVED for the stated test.** Let D₀=2, D₁=X, and Dₖ₊₁=XDₖ−Dₖ₋₁. Over the algebraic closure of a finite prime field, impose the three conditions
\[
 D_5(x)=3,\qquad x^4=2,\qquad D_7(x)^2=-1.
\]
There is exactly one possible characteristic, **113**. In that characteristic there is one common root, **66**. Its multiplicative order is **112**, and its seventh Dickson trace is **15** as the least nonnegative residue. Thus the three sides are outputs of a test whose inputs are the prime alphabet 2,3,5,7, a fourth power, and the requirement of a quarter-turn. The last two conditions are design choices in addition to choosing the solvable quintic. Solvability alone allows many other prime characteristics.

**Proof.** Use the free rank-five integral algebra with generator θ and relation D₅(θ)=3. Reducing by that relation gives
\[
 D_7(\theta)=-\theta^3+3\theta^2+3\theta-6.
\]
Compute the determinants of multiplication on the basis 1,θ,…,θ⁴:
\[
 N(\theta^4-2)=2599=23\cdot113,\qquad
 N(D_7(\theta)^2+1)=710770=2\cdot5\cdot17\cdot37\cdot113.
\]
If a common geometric root exists in characteristic p, both endomorphisms have zero determinant modulo p. Their integer gcd is 113. At that prime direct substitution of 66 gives all three equations. The first determinant is divisible by 113 exactly once, so the kernel of multiplication by θ⁴−2 modulo 113 has dimension one: a nullity of at least two would force divisibility by 113², by the integer Smith form. The dimension of that kernel is the degree of gcd(D₅(X)−3,X⁴−2) in the residue field, by the Euclidean algorithm. Hence the common root is unique even over the algebraic closure. Indeed 23 has a different common root of the first two equations, namely 8, and its seventh trace is 20 modulo 23, failing the third equation.

At 113 the direct evaluations are
\[
 66^4=2,\qquad 66^{16}=16,\qquad 66^{56}=-1,\qquad
 66^{28}=D_7(66)=15 \pmod{113}.
\]
The only prime divisors of 112 are 2 and 7; the tests at 56 and 16 prove full order. The outputs satisfy the integral triangle identity. Multiplication by 66 permutes all 28 cosets of the subgroup of order four transitively. This is exactly the decomposition of the complete 113-vertex graph in the earlier study. [Four-regular factors and their prime cycles](../triple_15_112_113_20261201/LEE.md)

**A count independent of how residues are written.** Join two field elements when their difference is one of ±1 or ±D₇(x). Replacing the chosen square root of −1 by its negative gives the very same graph. Its order is 113, its number of nonzero sites is 112, and its shortest odd cycle has length 15. For the last count, lift a walk to the square grid, mapping (a,b) to a+15b. The period lattice has perpendicular basis (8,7),(−7,8) with determinant 113. These vectors have grid length 15. Any period using coefficients with sum of squares at least two has Euclidean length at least √226>15. An odd closed walk must lift to a nonzero period, and eight horizontal plus seven vertical steps attain length 15. Thus the integer 15 can be recovered from the incidence relation without choosing a representative or reading a numeral.

## One cached evaluation of the colored number

Attach to a letter its ABC unit vector and the determinant-one transfer matrix
\[
 T=\begin{pmatrix}66&-1\\1&0\end{pmatrix}\quad\text{over }\mathbb F_{113}.
\]
The value of a concatenation is obtained by adding the populations and multiplying the two transfer matrices in order. Cache each full substitution block by its letter and depth. A partial prefix visits only the subtrees it needs. The trace at length n is Dₙ(66) by Cayley–Hamilton. The colors retain the order-sensitive prefix structure through its block pointers; the transfer alone reads only length. The [verifier](selection.py) folds both values over the same prefix and independently checks the trace by its adjacent-index recurrence.

| Prefix length | Populations (A,B,C) | Trace on the selected field |
|---:|---|---:|
| 5 | 2,1,2 | 3 |
| 7 | 3,1,3 | 15 |
| 15 | 6,3,6 | 18 |
| 112 | 43,26,43 | 60 |
| 113 | 43,27,43 | 66 |

The two multiplicative periods play different roles. The field unit 66 has order 112. The matrix T has order 38, since T¹⁹=−I, T²≠I and 19 is prime. This explains why traces at 112 and 113 recover D₂(66) and D₁(66): their exponents are −2 and −1 modulo 38, and the trace of an inverse in SL₂ equals the original trace. The value at 15 also has a characteristic-zero explanation, since D₁₅(θ)=D₃(D₅(θ))=D₃(3)=18. [Full Dickson and quintic construction](QUINTIC.md)
