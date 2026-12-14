# Nonbase double rows have a limit law over actual primes

Fix m≥4. Sample a prime p uniformly from (X,2X]. Let N_m(p) count the **nonbase doubled Type II rows** with Y<p that actually produce two short Type II witnesses. Let N_m(U) count all nonbase doubled divisor row–residue classes hit by a Haar-random profinite unit U. Then, as X→∞,
```
law(N_m(p)) → law(N_m(U)) in total variation,
E N_m(p) → E N_m(U) = Σ_(nonbase classes (Y,a)) 1/φ(mY−1).
```
The limiting random variable is almost surely finite. No independence of residue classes is asserted. In particular the result neither proves a Type II witness for arbitrary primes nor describes the ordinary/base doubled rows.

This transfers the [profinite convergence result](https://github.com/eliottcassidy2000/math/commit/97753e287dbb4c4f710c622c9e604ab86ae44d88) to actual primes. The only objects counted are the sparse classes from the [Pell ray classification](https://github.com/eliottcassidy2000/math/commit/d64eb07d9dcb6d354709cd06caca73935f34e5ee). The [cubic and quintic divisor-sum census](https://github.com/eliottcassidy2000/math/commit/d995108a3598953f7091c358fd7331517dbbe9db) gives A(T)=O_m(T^(1/3) log(2T)) for the number of such classes through row T.

## Truncate first, then control the growing tail

For a fixed cutoff T, all row moduli are fixed. The finite list of congruences is read by one residue modulo their least common multiple. Every class parameter a is a unit modulo q=mY−1: the classifier has a=−mu with u|Y², and both m and Y are coprime to q. The prime number theorem in fixed arithmetic progressions equidistributes p among the units of that least common multiple. Also, for fixed T and sufficiently large X, p>mT²; the classification's ordering cutoff guarantees that every detected double class really is a double Type II row. The finite-cutoff random variables therefore converge in distribution and expectation, with exactly the same joint dependence as for U.

For a tail cutoff M, use φ(q) ≫_ε q^(1−ε) and sum over dyadic blocks:
```
Σ_(classes with Y>M) 1/φ(mY−1) = O_(m,ε)(M^(−2/3+ε)).
```
Here the logarithm from A can be absorbed by taking a smaller ε in the totient estimate. This controls the Haar tail by linearity and Markov, without independence. The elementary totient bound follows by taking all sufficiently large p with (1−1/p)^(-1)≤p^ε, and absorbing the finitely many smaller factors into the constant.

For the prime tail split at Y=X^θ for any fixed 0<θ<1. Below that split, [Montgomery–Vaughan Brun–Titchmarsh](https://doi.org/10.1112/S0025579300004708) bounds the number of primes in (X,2X] in each class by O_(m,θ)(X/(φ(q) log X)), because q≤mX^θ. Dividing by the number of sampled primes gives the same reciprocal-totient tail bound up to a constant. Above the split, count **all integers**, not only primes: a progression contributes at most X/q+1. The dyadic count for the X/q part and the total class count for the +1 part give over X^θ<Y≤2X
```
O_m(X · X^(−2θ/3) log(2X) + X^(1/3) log(2X)).
```
After division by the number of sampled primes this is o(1). Ignoring the ordering constraint for these large rows can only overcount; it is not necessary to extend the fixed-window cutoff p>mY² into this range.

Thus the expectations of the omitted tails are O_(m,ε,θ)(T^(−2/3+ε))+o(1), uniformly in the prime box as X→∞. Markov also bounds the probability that truncation changes either count. For fixed T the two distributions on the truncated finite range converge in total variation. Apply the triangle inequality and let T→∞. The same expectation tail bound proves convergence of means.

## Quantitative transfer

[Ramanujan independently obtained the qualitative prime-box limit](https://github.com/eliottcassidy2000/math/commit/ac45ef49da49d8128e1d2463624eb8e01a94d066). The same proof gives, for every fixed 0<ε<2, the quantitative bounds
```
d_TV(law(N_m(p)),law(N_m(U))) ≪_(m,ε) (log log X)^(−2+ε),
|E N_m(p)−E N_m(U)|           ≪_(m,ε) (log log X)^(−2+ε).
```
Only O_m(T^(1/3)) distinct nonbase rows occur up to T, by the polynomial ray degrees (sum the O_m(T^(1/3)) first rung and the O_m(T^(1/5)log(2T)) remaining rungs). The least common multiple Q_T of the relevant row moduli thus satisfies log Q_T≪_m T^(1/3)log(2T). Take T=floor((log log X / log log log X)^3). Then Q_T≤(log X)^A for a constant A depending only on m. Using distinct rows rather than all row–residue classes matters here: several residues in one row do not enlarge the joint modulus. The [Siegel–Walfisz theorem, in the uniform form stated by Chapman and Chow](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/68A1E45E0D4034A52B30B508E2D17B99/S0308210524000969a.pdf/arithmetic_ramsey_theory_over_the_primes.pdf#page=6), approximates each unit-residue probability in the prime box by 1/φ(Q_T) with error O_(A,B)((log X)^(−B)) for arbitrary fixed B. Taking B>A+4 makes the sum of those errors negligible; the same holds when multiplying by the truncated count, bounded by T because at most one class can be hit per row. The fixed-window cutoff is valid uniformly since mT²<X for large X. The high-row integer bound above is power-saving (choose θ=1/2), and the two complementary sieve tails O(T^(−2/3+δ)), using sufficiently small δ and absorbing the third-log factor, give the stated rate. No effective Siegel–Walfisz constant is claimed.
