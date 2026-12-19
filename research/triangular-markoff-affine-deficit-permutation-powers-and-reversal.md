# Exact affine deficit with permutation powers, and a sharp reversal without them

This is a point-count refinement of [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5](https://arxiv.org/html/2612.27711v1#S5), not a claim about the effectiveness of any cryptographic construction. We keep the affine boundary named. A triangular boundary is indexed by the **first zero coordinate**, whereas a diagonal boundary is indexed by the **whole nonzero subset**. This is the same bookkeeping distinction as retaining a [named first boundary crossing](https://github.com/eliottcassidy2000/math/blob/e0e79cce00a022708eae4529bb1a600b6bed2359/research/pell-chord-two-rail-first-descent-and-drift-threshold.md), not a transfer of its dynamical lemma.

Let F and G be the triangular and diagonal models of §5, with the same nonzero pure coefficients and nonzero constant. The mixed monomial has positive exponent in every variable, so it vanishes on the boundary. Assume their torus counts agree (for example by exponent-only star-equivalence). Suppose every diagonal exponent of each model is coprime to q−1, so each single-variable power permutes the field. Then with either an absent or present mixed term,
```
N_aff(G) − N_aff(F) = (q^(n−1) + (−1)^n)/(q+1).
```
In particular it is independent of the mixed coefficient, the off-diagonal exponents, and the nonzero coefficients. For n≥2, G has strictly more affine points, with leading difference q^(n−2). No bound on q in terms of the exponents is needed in this case.

## Exact boundary calculation

For k active variables define C_k=((q−1)^k−(−1)^k)/q. This is the number of ways k nonzero field elements have a prescribed nonzero sum; direct induction gives C_0=0 and C_(k+1)=(q−1)^k−C_k. Nonzero coefficients can be absorbed. On a triangular prefix of length k, the triangular power map on its torus is bijective: when earlier coordinates are fixed, the next marked monomial is a fixed nonzero multiplier times a permutation power. Thus its count is C_k regardless of off-diagonal powers. If the first zero is in slot k+1, the n−k−1 later coordinates are completely free. Therefore the triangular boundary contributes B_F=Σ_(k<n)q^(n−k−1)C_k, the first-zero decomposition used in §5.

For the diagonal boundary, each nonzero subset of size k contributes C_k, hence B_G=Σ_(k<n)binom(n,k)C_k=q^(n−1)−C_n. The last identity follows by counting the full affine linear hyperplane after relabeling by permutation powers, then removing its torus. Summing the two geometric progressions in B_F yields B_F+C_n=q^(n−1)−(q^(n−1)+(−1)^n)/(q+1). Subtract. The common torus plays no further role. When b=0 this gives an exact affine count for each model.

## Coefficient average and reversal

The **mean** affine deficit still equals the displayed value for arbitrary exponents, if the torus transport is independent of the coefficients. Fix a nonzero constant and sample the pure coefficients independently and uniformly from the nonzero field elements. At any point with exactly k active pure monomials, their coefficient-weighted values are independent uniform nonzero elements, so the expected root indicator is C_k/(q−1)^k. There are (q−1)^k q^(n−k−1) triangular points with first zero k+1 and (q−1)^k diagonal points per nonzero subset of size k. Averaging therefore gives the same calculation. For n=2 with matched first exponents the pointwise difference is just the single-root count for the second diagonal summand on the other axis. Its distribution is g with probability 1/g, and zero otherwise, where g=gcd(e_2,q−1). Its mean is one and variance g−1.

Without permutation powers the sign can reverse as soon as n=3. If C_S denotes the diagonal torus count on subset S, and the named prefixes and full torus have been transported, the exact difference in three variables is
```
C_{2}+C_{3}+C_{13}+C_{23} − (q−1) C_1 ≥ −(q−1)^2.
```
At every q of characteristic >2, use constant one, coefficients (−1,1,1), and all pure triangular and diagonal exponents q−1. Use the product with coefficient −1 as the mixed monomial on both sides. The named torus monomials agree identically, and prefix counts agree. Here C_1=q−1 and each of the four positive terms is zero (the two-element {2,3} term also vanishes if characteristic is not 3; for characteristic 3 it instead contributes (q−1)^2). Thus the negative bound is sharp in characteristic >3. Over F5 both tori have 16 points and the affine counts are 36 triangular versus 20 diagonal. The gap is −16. This separates a coefficient-averaged positive bias from any false pointwise comparison.

## Replay

Enumerated all affine points in 36 permutation-power tests: q=3,5,7,13 and n=2,3,4 with b=0,1,2. In these tests take triangular monomials x1…xj, diagonal monomials y_j, and diagonal mixed y_n times product_(j<n) y_j^(q−1). The prefix-product bijection on the torus preserves the mixed value. All cases match the exact formula. For q=13, b=1, the affine counts are 12/13, 157/169, 2040/2197 in dimensions 2,3,4; the differences are 1,12,157. The F5 nonpermutation example was also replayed directly.
