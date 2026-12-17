# Exact reciprocal prices and the cubic wheel saturation term

Let R(lambda) be the limiting support function for alternating half-gap subsequence selection, with selection worth one and each bad gap costing lambda. By the [weighted fair-color transfer](https://github.com/eliottcassidy2000/math/blob/5dcd1001049e2542c0a444fb57c4069862d4ff88/research/gauss-gilbreath-weighted-growing-wheel-markov.md), the growing-wheel limit equals the fair-bit calculation. For every integer k>=4,
```
R(1/k) = 1 - 1/(2k) + (9k+6)/(k(36k²+48k+7)).
```
Consequently the [known curvature](https://github.com/eliottcassidy2000/abstract-structures/blob/c873051c1b4ae45f50f82ca39dc590919987cdfd/research/gilbreath-fair-matcher-small-penalty-curvature.md) has the following sharper form, **for all real positive lambda** tending to zero:
```
R(lambda) = 1 - lambda/2 + lambda²/4 - lambda³/6 + O(lambda⁴).
```
Equivalently at allowed defect density 1/2−epsilon, the limiting smallest omitted fraction is epsilon²+(4/3)epsilon³+O(epsilon⁴). The model remains wheel-based, not an independence claim about actual primes.

## Score transition and invariant strip

Scale rewards by k. State 2c+e represents previous color c and next expected gap bit e. Taking bit b earns k−[(b xor c)!=e] and goes to state 2b+1−e; skipping uses the same state and earns zero. After each letter, subtract the best score. A score below −k−1 can be dropped: any two starting states can imitate one another by skipping at most one initial selection and paying at most one extra mismatch. Use c0=−k−2 as the dropped sentinel. After a 1, interchange the color names in the score vector. The next bit in these coordinates is still fair.

The following table gives the closed reachable strip. Endpoints shown are inclusive. Write j'=min(j,k−1) in the C row, and j''=min(j+1,k−1) in the D row. Except for T and G, exactly one branch adds k and the other adds k−1; T and G add k in both. This follows by taking the maximum in the two updated slots.

| State | Normalized vector | Next on 0 | Next on 1 |
|:---|:---|:---|:---|
| T | (0,0,c0,c0) | A1 | E |
| E | (0,−1,−k,−k) | A2 | G |
| F | (0,−2,−k−1,−k) | A3 | H |
| G | (0,0,1−k,−k) | A1 | E |
| H | (−1,0,1−k,−k−1) | T | F |
| A1 | (−1,0,c0,c0) | T | F |
| Aj, 2<=j<=k | (−j,0,c0,c0) | B(j−1) | C(j+1) |
| B1 | (0,−1,c0,c0) | A2 | G |
| B2 | (0,−2,c0,c0) | A3 | H |
| Bj, 3<=j<=k−1 | (0,−j,c0,c0) | A(j+1) | D(j−1) |
| Cj, 3<=j<=k+1 | (0,−j,c0,−k) | A(j'+1) | D(j−1) |
| Dj, 2<=j<=k | (−j,0,1−k,c0) | B(j−1) | C(j'') |

From the all-zero initial scores the vector after one letter is (0,0,−k,−k), and the second letter gives A1 or E. The strip is irreducible. The A-to-C-to-A route ascends by two until it reaches A(k). In reverse direction the walks A(k) -> B(k−1) -> D(k−2) and D(j) -> B(j−1) -> D(j−2) descend to D2 or D3. Those lead through B1 or B2 to the named low states, which give access to both A2 and A3 and thus to all A states. Their exits give all B and C states, hence also all D states, and the remaining named states connect by the displayed arrows. For k=4 or 5 the same routes terminate at D2 or D3 immediately.

## Stationary certificate

Here are unnormalized weights, with total D=36k²+48k+7; half-integers are intentional. Let 'same' mean that the given index has the parity of k, and put u=9k.

- A(k)=24k+4. For j<k use A(j)=u+9j−3 if j is same, and u−9j+15 otherwise.
- B(k−1)=15k+5/2. For j<k−1, B(j)=u+9j+15 if j+1 is same, and u−9j−3 otherwise.
- For j<k−1 use C(j)=B(j−2). At j=k−1,k,k+1 the weights are respectively 21k−17/2, 12, and 12k+2.
- For j<k−1 use D(j)=A(j)+18 if j is same, and A(j)−18 otherwise. D(k−1)=6 and D(k)=6k+1.
- T=F=u+6−9(−1)^k, E=A1, G=A2, H=A3.

The balance equations are obtained by summing the weights of the incoming arrows and dividing by two. For example the interior B(j) receives A(j+1)+D(j+1), giving the two interior B formulas, and A(k) receives B(k−1)+C(k−1)+C(k)+C(k+1)=48k+8. Across the interior C and D states, C(j) receives A(j−1)+D(j−1) except at the capped boundary, and D(j) receives B(j+1)+C(j+1) except at its last two indices. Substitution in the table gives the stated weights at the capped boundary and five named states as well. Summing the two arithmetic progressions for each indexed family plus the boundary terms gives D. These transition, normalization and balance identities were checked in exact half-integer arithmetic at all k from 4 through 100.

Because only T and G avoid the half-unit average loss, the resulting rate is 1−1/(2k)+(T+G)/(2kD). Their weights sum to 18k+12, giving the exact formula.

## Off-grid consequence

Expand the reciprocal formula at zero. The smooth comparison function with the resulting cubic terms differs from the true support by O(lambda⁴) at every reciprocal grid point. For lambda between consecutive grid points, convexity traps the support between the adjacent chord and the two outer chord extensions. All involved mesh lengths are O(lambda²), and the smooth comparison has bounded second derivative, so the extra error is O(lambda⁴). This proves the cubic coefficient off grid as well.

For the omission formula, the supporting-line optimization is the supremum of lambda*epsilon−lambda²/4+lambda³/6+O(lambda⁴). Only lambda=O(epsilon) can maximize for small epsilon: the quadratic loss excludes larger small prices, and strict improvement over the take-all tangent excludes prices bounded away from zero. Maximizing the smooth cubic in that range gives lambda=2epsilon+O(epsilon²). Substitution gives epsilon²+(4/3)epsilon³+O(epsilon⁴), and the uniform error bound preserves these coefficients.
