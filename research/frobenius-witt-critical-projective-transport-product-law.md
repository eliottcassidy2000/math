# Projective transport of critical Witt multijet slopes

[Euler's exact three-node Vandermonde slope](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c379765708c754bdcc501cad0864b054ae361d7e/sources/frobenius-witt-transport-sharp-density-index.md) is the first case of a projective covariance law. This law works for arbitrarily many jets in the critical three-mark range with one plane at each node. It also exhibits an exact product formula for *changes* of slopes across primes, not a bound on their absolute sizes.

Let K be the fraction field of a complete DVR with residue size q, with normalized absolute value, and let d be even. Use m=3 marks (D=3 alternating entries) with g=3d/2 distinct integral nodes lambda_i and one wedge plane per node. The three-mark fixed-node result gives linear worst relative density S_t ~ kappa(lambda)t. Take
```
G = [[a,b],[c,e]] in GL_2(K),  s_i = c lambda_i + e,
mu_i = (a lambda_i + b)/s_i
```
with all s_i nonzero and all mu_i integral. Then
```
kappa(mu)/kappa(lambda)
 = |det G|^(−3 d(d−1)/2) prod_i |s_i|^(2(d−1)).
```
Scaling the representative matrix G does not change the factor since 2g=3d.

## Homogeneous annulus, not a cutoff error

Write a dual test as a three-component polynomial F of degree <d. Let B be the standard coefficient lattice in K^(3d) and use additive Haar measure of B equal to one. For an integral node vector lambda, let
```
f_lambda(F) = prod_i ||F(lambda_i)||^(−2),
```
where the norm of an evaluation is its maximum coordinate norm. By the positive primitive-layer Fourier expansion (with the critical dimension and total weights equal), kappa(lambda) is the integral of f_lambda on B minus pi B. The integral converges: on the primitive shell, the fixed-node lattice partition leaves independent deep evaluations of dimension three, each weighted with exponent two. Hence f_lambda is integrable on any bounded subset away from the origin, by dilation and finitely many ordinary shells.

For every full O-lattice L, the integral on L minus pi L equals the integral on B minus pi B. Indeed f_lambda(pi F)=q^(3d) f_lambda(F), exactly canceling Haar dilation. The signed difference between the shell integrals is the integral of f_lambda times 1_L−1_B minus its dilate; both supported away from zero, and identical after change of variables. Thus one can use a transported coefficient lattice without introducing an unknown cutoff correction.

On scalar polynomials define T by (TF)(z)=(cz+e)^(d−1) F((az+b)/(cz+e)), and apply it in all three coordinates. In the homogeneous degree-(d−1) frame this is a symmetric power. The scalar determinant is (det G)^(d(d−1)/2): check on a diagonal matrix by multiplying the monomial eigenvalues, on elementary unipotent matrices by triangularity, and on swaps by reversing the basis. For each named node, (TF)(lambda_i)=s_i^(d−1) F(mu_i). Substitution into the primitive-shell integral contributes the product of |s_i|^(2(d−1)), and the Jacobian of T in all three coordinates contributes the inverse absolute determinant to the third power. The transported shell TB minus pi TB can then be replaced by the standard shell. This proves the formula without requiring integral diagonalization of T.

## Vandermonde and an arithmetic check

For d=2 (three nodes), the factor is exactly |Delta(lambda)/Delta(mu)| because each pairwise difference transforms by det G/(s_i s_j). This gives an independent reason the product kappa(λ)|Delta(λ)| is projectively invariant; it is not an accident of the dyadic or ternary tree.

For d=4 (six nodes), multiplying every node by pi^h scales the slope by q^(18h), without doing a six-node Fourier enumeration. For a less symmetric test over Q, send (1,2,3,4,5,6) to (60,30,20,15,12,10) by z↦60/z. The scalar is
```
R = (prod lambda_i)^6 / (det G)^18 = 720^6/60^18 = 300^(−6).
```
Thus the three altered finite-place slope ratios are 2^12, 3^6, 5^12; every other finite-place ratio equals one. Their product is 300^6, exactly canceled by the ordinary archimedean character |R|. More generally any such rational coordinate change between integral rational node banks changes the finite-place slopes by absolute values of one common nonzero rational scalar R. This balances the *transformation factor*, not an archimedean Witt theory, a height bound, or a claim that all six-node configurations are projectively equivalent.

## Archive transfers

* [Cayley permutohedron](https://github.com/eliottcassidy2000/math/commit/0432adb3568ec05c8257368a8896673317c7b298): independent-set membership is only the structural shadow, not a realizability certificate. Here a collision profile similarly does not justify replacing a precise transport by an arbitrary matching of node lists.
* [Fibonacci Berggren transplant](https://github.com/eliottcassidy2000/math/commit/819ffd9f3021d09d11d8ba4b5d434245aed12494): keeps the factor charged by the chart and the named current separate. Here the individual s_i and determinant produce the change of projective frame.
* [Golden frieze cut necklace](https://github.com/eliottcassidy2000/math/commit/7fb518380d3fa6385e71b935e97d7408f59408de): a transported cut need not be the literal original cut. The annular integral gives an exact counterpart: the two shells need not coincide, but their signed difference integrates to zero at critical homogeneity.

The proof does not cover angular divergences with heavier node multiplicities, four or more marks, or mixed-eigenvalue integral gluing beyond these split wedge models.
