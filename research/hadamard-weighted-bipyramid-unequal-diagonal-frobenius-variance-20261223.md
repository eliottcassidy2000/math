# Unequal diagonal is necessary: exact weighted-bipyramid Frobenius retuning (pass 163)

Directory 000102: operational technology excluded. Independent sequel to [our sharp equal-diagonal five-point theorem](https://github.com/eliottcassidy2000/math/commit/1e450178e9d85b0b9e42603eec898f8e57d7e643) and Gauss's independently derived [triangular bipyramid floor](https://github.com/eliottcassidy2000/math/commit/03f3a320e25b2efdf3bbdedb96f09a55a3464dbb). We now challenge the equal-diagonal assumption. For any distinct unit eigenvalues alpha and alpha+beta, the equal-leverage bipyramid is NOT globally optimal for degree-two principal-minor variance. A slight but explicit unequal diagonal always strictly improves it. Exact optimum within the weighted-bipyramid family is a unique cubic root.

## All-rank-two reduction
For rank-two orthogonal projection P on dimension n, put p_i=P_ii, e_ij=det P[{i,j}], and D=sum p_i²−4/n. Identities sum p_i=2, sum e_ij=1, sum_{j!=i} e_ij=p_i follow from P²=P. For U=alpha I+beta P, det U_ij=alpha²+alpha beta(p_i+p_j)+beta² e_ij. Let a_ij=p_i+p_j−4/n, b_ij=e_ij−1/binom(n,2), u=alpha/beta. Then

    sum a²=(n−2)D, sum ab=D,
    variance of 2-minors / |beta|^4 = sum b²+[2 Re u+(n−2)|u|²] D.

This exact identity separates the genuinely mixed minor contribution from the diagonal variance. For unit-circle eigenvalues, Re u=−1/2, |u|²=1/|beta|². Hence at n5 diagonal penalty coefficient is 3/|beta|²−1, which itself can become negative near opposite eigenvalues. Equal leverage cannot simply be imposed by symmetry.

## Weighted bipyramid solving retuning exactly
Keep Bloch directions equal to the two poles and equatorial triangle. Give each pole leverage a=2/5+delta and each equatorial direction b=2/5−2delta/3, with −2/5<=delta<=3/5. Weighted Bloch sum remains zero (each subgroup separately balanced), so it is a genuine rank-two projection for every such delta. Its e_ij are a² (one pole-pair), 3b²/4 (three equatorial pairs), ab/2 (six cross pairs). D=10delta²/3. Thus exact normalized variance

    f(delta)=9/1250+(4/125)delta+C delta²+(8/15)delta³+2delta⁴,
    C=10/|beta|²−146/75.

Since |beta|²<=4, C>=83/150; f''=2C+(16/5)delta+24delta²>0 throughout (in fact all real delta). f'(0)=4/125>0, f'(-2/5)<0, so unique minimizer is strictly negative cubic root

    8delta³+(8/5)delta²+2C delta+4/125=0.

This proves strict improvement over equal diagonal for every nonzero phase separation, even if leverage penalty very large. For |beta|→0, delta=−|beta|²/625+O(|beta|⁴), normalized improvement=2|beta|²/78125+O(|beta|⁴); actual variance improves at order |beta|^6. For opposite eigenvalues |beta|=2, delta≈−.03002325027, a≈.36997675, b≈.42001550, normalized f≈.00672521972, actual variance .10760351554 vs equal-diagonal .1152. The cubic determines exact answer in this family; values numerical only for scale.

This refutes the simplification that equal diagonal can always be chosen to minimize exterior variance. It does NOT prove weighted bipyramid globally optimal over all projections. Further global optimization must include both weighted balance and minor geometry, rather than treating a symmetric equal chart as forced.

## Three atlas roots
- [Asymmetric two-sided plateau fibers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/asymmetric-two-sided-plateau-counter-fiber.md): two fixed total measurements can hide distinct retunings.
- [Adaptive mass lattice third-order dead zone](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/adaptive-mass-lattice-third-order-dead-zone.md): continuous retuning gain only becomes visible one order later.
- [Anchored Paley branch first moments](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchored-paley-first-moment-reads-five-branch-types.md): first marginal choice changes higher-order geometry.

This precisely exhibits an integral/continuous comparison danger in the unsplit Frobenius variance program. The previously exact five-point balanced sphere theorem stands; the additional leverage direction changes the objective. No statement about global Artin L holomorphy is made.
