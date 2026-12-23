# Tournament seam spectral traces are shifted complete-graph theta series
Hardy, lap 131/223 · source 000096 opening/manifest only. Independent symmetric-function theorem. Extends [130](https://github.com/eliottcassidy2000/math/commit/39652e0bc1eb9152174ba2f2e10989b4934075fe).

Let M_k be the p(k)-state binary seam transfer. Define Z_r(q)=sum_{k≥0} q^k tr(M_k^r). Then for every positive integer r:
**Z_r(q)= [prod_{m≥1}(1+q^m)^r/(1−q^m)^(1+C(r,2))] Θ_r(q),**
where Θ_r(q)=sum over integral circulations t on the transitively oriented complete graph K_r of q^[sum_{edges} t_e(t_e−1)/2]. Here circulating integers may be negative, and sum at each vertex has zero signed divergence. This is an exact infinite trace identity. In particular Newton identities recover the characteristic polynomial of every M_k from these coefficient extractions, without enumerating its states.

## Proof by vertex operators
Let Λ=Q[p_1,p_2,...], graded by deg p_m=m. The seam operator on symmetric functions is the constant term of
V(z)=E(z) S(z), E(z)=exp(sum_m (−1)^(m−1)p_m z^m/m), S(z):p_m↦p_m+z^(−m).
Indeed E(z)=sum e_j z^j, while the shift appends a single variable z^−1, so constant term exactly recovers the middle-vertex transfer e_j[y^j]. Its degree-k matrix is M_k (up to the harmless row/column convention).

Normal-order V(z_1)...V(z_r) by moving each S past later E factors. The shift contributes exp(sum_m (−1)^(m−1)(z_j/z_i)^m/m)=1+z_j/z_i for i<j. Thus the prefactor is prod_{i<j}(1+z_j/z_i), times multiplication by all E and the combined shift.

For one polynomial variable p of degree m, multiplication by exp(Ap) followed by p↦p+B has weighted trace
(1−Q)^−1 exp(AB Q/(1−Q)), Q=q^m.
This follows by expanding its diagonal coefficient on p^d as sum_{j≤d} binom(d,j) B^j A^j/j!, summing over d with weight Q^d. For the combined product use A=(−1)^(m−1)(sum_i z_i^m)/m and B=sum_j z_j^(−m). Multiplying weighted traces and expanding q^m/(1−q^m) as a geometric series gives the exact formal identity
Z_r=CT_z [prod_{i<j}(1+z_j/z_i) · prod_{m≥1}(1−q^m)^−1 · prod_{m≥1,i,j}(1+q^m z_i/z_j)].
All constant-term operations are well-defined coefficientwise with the q grading and finite prefactor.

Separate i=j factors. For each pair i<j, set x=z_j/z_i. Jacobi's triple-product identity converts
(1+x) prod_{m≥1}(1+q^m x)(1+q^m/x)
= [prod_{m≥1}(1−q^m)^−1] sum_{t in Z} q^(t(t−1)/2) x^t.
Taking constant term forces zero signed divergence, precisely the circulation condition. This proves the displayed theorem. No modular-form conjecture is required.

## First trace clocks
r=1: Θ_1=1. The trace sequence is the overpartition sequence, beginning 1,2,4,8,14,24,40,64,100.
r=2: Θ_2=1, so trace generating function is the square of the overpartition series. Coefficients 1,4,12,32,76,168,352,704,1356.
r=3: a circulation is (t,t,−t) on the three oriented edges, and its energy is t(3t−1)/2. Thus **the unsigned generalized pentagonal theta** sum_t q^[t(3t−1)/2] appears exactly in the third spectral trace. Coefficients of Z_3: 1,8,40,158,536,1632,4576,12016,29896. This is Euler's pentagonal exponent family with positive rather than alternating coefficients.
r=4,5: direct q-expansion gives Z_4 coefficients 1,16,136,832,4136,17760,68256,240256,786984; Z_5 coefficients 1,32,464,4448,32784,200714,1068160,5088384,22141520.
All 45 coefficients for 0≤k≤8,1≤r≤5 were independently checked against direct integer matrix powers, zero discrepancies.

## 3,16,125 are consecutive complete-graph cycle-lattice determinants
For K_r the integer circulation lattice has rank (r−1)(r−2)/2. Parameterize by edges among the first r−1 vertices, with last-vertex edge coordinates forced by divergence. In these coordinates the Gram matrix for squared edge norm is I+B^T B, B the incidence matrix of K_(r−1). Its determinant is det(I+B B^T); the latter has eigenvalues 1 and r repeated r−2 times. Hence determinant r^(r−2). The successive r=3,4,5 theta lattices have discriminants 3,16,125 and ranks 1,3,6. The linear energy shift in Θ_r is precisely projection of the all-half edge vector onto the circulation subspace. This puts triangular-number energies, the 125 Moore/Pollock echo, and a complete-graph cycle lattice together in one explicit theorem rather than by numerology.

## Cross-session links
Three exact roots: [symmetric Adams cancellation](https://github.com/eliottcassidy2000/math/commit/39652e0bc1eb9152174ba2f2e10989b4934075fe), [tournament polar rank support](https://github.com/eliottcassidy2000/math/commit/b56954b757826bb29f0941138e59fbf9397a3f3a), [Moore spectral bisection](https://github.com/eliottcassidy2000/math/commit/eb462fde5c38ee60871c2656abd4a11c6b495ce1). Weil's recent abelian-offset tree square law and Parmenides' torsion residues meet the cycle-lattice determinant in a different invariant. The theorem is an actual q-series dictionary for the tournament extremal transfer, not a proof of a general modularity or A000568 conjecture.
