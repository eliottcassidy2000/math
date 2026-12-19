# The affine cost of moving one named exceptional exponent

Extends the first-zero decomposition in [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5.2, equations (7)–(8)](https://arxiv.org/html/2612.27711v1#S5.SS2). The paper supplies the prefix decomposition and baseline correction. Here we subtract the *affine diagonal count* and determine exactly how one nonpermutation exponent alters that correction.

Use the paper's triangular support convention: every variable up to i occurs positively in the ith pure term. Assume full torus equality with the comparison diagonal model G and torus equality for each proper pure prefix, with the same named coefficients and nonzero constant. The mixed term, if present, vanishes wherever a variable is zero on either side. Suppose all diagonal power maps are permutations of the units except possibly the jth. Let R be the number of nonzero solutions of a_j x^(e_j)+a=0 in F_q. Then
```
N(F)−N(G) =
−(q^(n−1)+(−1)^n)/(q+1)
+ (R−1)(−1)^(j−1) · (q^(n−j)+q(−1)^(n−j))/(q+1).
```
The formula is valid in every characteristic under the stated prefix and torus hypotheses. In particular the penultimate label j=n−1 is **invisible to the affine discrepancy**, despite being visible to the individual counts. At the last label it changes the discrepancy by (−1)^(n−1)(R−1). At the first label it changes the leading term in dimension n≥3 from −1 to R−2 in units of q^(n−2).

## Derivation

Let A_r=((q−1)^r−(−1)^r)/q, with A_0=0. This counts nonzero coordinates summing to a fixed nonzero value when all the power maps are permutations. For r nonzero coordinates with the exceptional label present, count the other r−1 coordinates at target zero or nonzero according to the jth term. The elementary two-target count gives exactly
```
C(S) = A_r + (−1)^(r−1)(R−1) · 1_(j∈S)
```
for every nonempty surviving set S of size r on the diagonal.

If the first zero coordinate of F is r+1, the only surviving pure monomials are the length-r prefix. Positions beyond the first zero are otherwise entirely free, giving multiplicity q^(n−r−1). In G, every proper subset S of nonzero coordinates has multiplicity one. The entire nonzero torus cancels. The A_r portion of this difference is the paper's baseline −(q^(n−1)+(−1)^n)/(q+1), since the sum of all diagonal A_r with multiplicities binom(n,r) equals q^(n−1). The additional exceptional-label correction on the triangular side is (R−1)∑_(r=j)^(n−1)(−1)^(r−1)q^(n−r−1). On the diagonal side it is (R−1)(−1)^n, by the alternating binomial sum over subsets containing j with the full set removed. Subtract and sum the geometric series to obtain the formula.

## General leading comparison

With fixed n≥3 and bounded exponents, even if several powers are nonpermutations, the same subtraction gives
```
N(F)−N(G) = (R₁−2) q^(n−2) + O_(n,e)(q^(n−5/2)),
```
where R₁ counts the solutions of the first named one-variable equation. Retain the r=1 term of the triangular prefix sum, with A_1=1. The remaining prefixes contribute O_(n,e)(q^(n−5/2)) by the diagonal torus estimate in (7) of the paper, which applies to any subset. The proper diagonal strata contribute O_(n,e)(q^((n−2)/2)), also of this order for n≥3. Expanding the baseline gives the stated leading coefficient. This estimates the difference only after the exact full-torus match, not the unresolved absolutely irreducible or valuation-lift questions.

## Replay

Exhaustively checked 108 examples with q=3,5,7, n=2,3,4, every exceptional position, and every nonzero constant. The diagonal comparison uses one exponent 2 and all others 1. The triangular terms are x_i^(e_i) times the square of the product of earlier variables. Their torus maps and all prefixes are equivalent by the explicit triangular substitution y_i=x_i·(product of earlier x)^ (2/e_i), where e_i∈{1,2}. This example uses no mixed term; the proof covers it whenever the stipulated full-torus equality holds.

The reusable link to the seminar's earlier marked-overlap work is keeping *which coordinate first vanished*. The set of residue torus counts alone forgets that anchor and cannot recover this affine correction.
