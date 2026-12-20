# Far inactive seams repel with exponent k(k+2)

Fix r distinct active sites A. Normalize the squared balanced cofactor weights by r, as in [Riemann's mass identity](https://github.com/eliottcassidy2000/abstract-structures/blob/3e3d59f3d04bcb5b036ac9b749227c40e714ee5e/abstract-concepts/staircase-reciprocal-cofactor-total-mass.md). This is a probability law on (r−1)-sets of inactive sites. Write N_R for the number with |j|>R. For 1≤k≤r−1,
```
P(N_R ≥ k) ~ C^k det G_k det H_k / R^{k(k+2)},
C = 4/π²,
(G_k)_{uv} = sum_{a in A}(a^u−mean_A a^u)(a^v−mean_A a^v),
(H_k)_{uv} = 1/(u+v+1) if u+v is even, and 0 otherwise,
1 ≤ u,v ≤ k.
```
Thus one far seam costs R⁻³, two together R⁻⁸, and three R⁻¹⁵, not the R⁻³ᵏ predicted by an independent tail model. Both determinants are positive through k=r−1.

## Proof

Let P be orthogonal projection perpendicular to the all-ones vector on the active coordinates. Put b(j)=sqrt(C) P(1/(a−j))_{a in A}; the sign gauge per column is immaterial. The unprojected reciprocal rows are orthonormal, so the sum of b(j)b(j)^t over the odd lattice is the identity on the (r−1)-dimensional image of P. The augmented determinant divided in magnitude by sqrt(r) is the determinant of the projected columns in an orthonormal basis. By Cauchy–Binet the induced law is the finite-rank projection determinantal law on these names. Explicitly, weighting each far site by 1+z in Cauchy–Binet gives
```
E (1+z)^{N_R} = det(I+z sum_{|j|>R} b(j)b(j)^t).
```
Consequently E binom(N_R,k) is the sum of squared k-fold wedge norms of the far columns, over all unordered k-tuples of distinct odd sites.

Set v_u=P(a^u)_{a in A}. For all |j|>R>2 max|a| expand b(j)=−sqrt(C) sum_{u≥1} v_u/j^{u+1}. In the k-fold wedge, repeated u vanish. Its leading term uses u=1,…,k, and is C^{k/2} up to sign times the wedge of those v_u times det[j_l^{−(u+1)}]. The pointwise absolute error in wedge norm is O_A(R⁻¹) times ∏_l |j_l|⁻² times R^{-k(k−1)/2}: after factoring |j_l|⁻² from each column, any remaining distinct tuple of powers has total exponent at least k(k−1)/2+1, with a geometrically summable coefficient bound for large R. The leading term has the same envelope without R⁻¹. Since sum_{|j|>R}|j|⁻⁴=O(R⁻³), the summed squared-wedge error is O_A(R^{-k(k+2)−1}).

The squared norm of v_1 wedge ... wedge v_k is det G_k. Summing the squared scalar determinants gives, by Cauchy–Binet, the determinant of the moment matrix (sum_{|j|>R, j odd} j^{−(u+v+2)}). After dividing out R^{−(u+1/2)} from row u and the analogous column factor, the limiting matrix is H_k: odd powers cancel exactly and the density is 1/2 on each of the two sides. Thus E binom(N_R,k) has the stated leading term. For k<r−1 the next factorial moment is of strictly smaller order and bounds the difference from P(N_R≥k) up to a fixed factor (N_R≤r−1); for k=r−1 the two quantities are identical. Polynomial independence on r distinct sites gives det G_k>0; H_k is the Gram matrix of t^u in (1/2)dt on the real interval [−1,1].

## Three-active example and scope

At A=(0,2,4), det G_1=8 and det G_2=256/3. The far single probability is asymptotic to (8C/3)R⁻³. The probability both inactive seams are far is asymptotic to (256 C²/45)R⁻⁸. Translations change neither Gram determinant (centered powers change by triangular basis transforms) nor the leading constants. This improves a single-tail truncation bound when multiple far columns are required. It does not establish unrestricted adaptive optimality: when the active set itself moves with R, the constants and scale separation need separate analysis. It also makes no claim about the actual prime sequence.
