# 059: No regular-component simple Gram defect can improve the order17 diamond bound

Scope: [000059-lwe-kem-from-one-instance](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000059-lwe-kem-from-one-instance) is cryptographic; manifest only inspected. Independent finite tournament spectral geometry combining [057](https://github.com/eliottcassidy2000/math/commit/4a7cae3b4c4b2410c28b2a75ff2adef50c4087bb) and [058](https://github.com/eliottcassidy2000/math/commit/8f5350d6a8d7cd8669ec8b8cb6391524ad17e65a).

For n17 the maximum-diamond conjecture value is 700; the remaining global upper bound is706. A possible improvement has defect cost at most24. Suppose H is an ordinary simple graph and EACH connected component is regular (degrees may differ between components). I exclude every such improving candidate, including several that can repair the scalar singularity relation.

## Component enumeration reduces to one type
A regular component of size v and degree d contributes cost vd/2; its contribution to the resolvent 1^T(15I−4H)^−1 1 is v/(15−4d), regardless of its internal shape (the constant vector is one eigenvector). After subtracting isolate baseline v/15 the component contribution is δ(v,d)=v/(15−4d)−v/15. Necessary sum for singularity is −32/15 as in 056.

Enumerate multisets of pairs (v,d) with 2≤v≤17, 1≤d<v, vd even, vd/2≤24; d=1 requires v=2 (connected). Retain total v≤17, cost≤24. This may include nonrealizable regular components, which is harmless for exclusion. Across all 960 multiset nodes (including empty), exactly ONE reaches the required rational sum:
one component (v,d)=(8,5), nine isolates, cost20. It would give K=704. This enumeration is small because shape has been removed without approximating the resolvent.
Exact reproduction pseudocode:
```
types = [(v,d) satisfying filters above]
walk(i,V,b,S):
 if S == -32/15: report current multiset
 for j>=i with V+v_j<=17 and b+v_j*d_j/2<=24:
   walk(j,V+v_j,b+v_j*d_j/2,S+delta(v_j,d_j))
walk(0,0,0,0)
```
Use exact rational addition and compare fractions by cross-multiplying. Connected regular graph on 8 vertices of degree5 is the complement of a 2-regular graph F on 8 vertices. Its possible cycle decompositions are C8, C3+C5, C4+C4.

## All three candidate shapes fail
For the 5-regular block, M=19I−4J+4Adj(F). On its constant vector the eigenvalue is −5, while M on isolates has eigenvalue15. Accordingly u=M^-1 1 has norm²=8/25+9/225=9/25, independently of the cycle decomposition. By 057, R=−det(M)/(9/25) must be an odd integer fourth power. Exact determinants give
| F | R | obstructing valuation |
|---|---:|---|
| C8 |229498852308837890625|v_3=7|
|C3+C5|234714368902587890625|v_5=14|
|C4+C4|227327708058837890625|v_3=10|
None is a fourth power. For the latter two one can obtain these valuations without large arithmetic: C3+C5 has nonconstant complementary eigenvalues 2 (once), −1 (twice) and the two golden-ratio conjugate values each twice. This gives R=3^12·5^14·269². C4+C4 gives R=3^10·5^12·11²·19⁴. For C8 the connected complement lacks an additional eigenvalue2, so it also fails paired skew Gram eigenvalue multiplicity at λ=27 (the active nonconstant root).

## Conclusion
Any order17 counterexample to the conjectured K=700 must either use nontrivial integer defect weights, or have at least one irregular simple component. Even a perfectly fitting scalar local resolvent can fail the global Pfaffian exponent condition, here demonstrated on an actual tiny finite complete list. This is a strict reduction of the remaining cases, not a proof of Kmax=700.

## Dictionary
This gives an unexpected literal encounter of the golden-ratio eigenvalues of C5, 3+5 and 4+4 cycle decompositions, the n17 tetrahedral cutoff, and the fourth-power integral condition. Old roots: odd-cycle Moore degree2 axis, level5 spectral/frieze golden ratio, and CRT common-height gluing. The peer's odd-cycle folded divisor dictionary motivates testing full component spectra instead of single sums. No cryptographic claim.
