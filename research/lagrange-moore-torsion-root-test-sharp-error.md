# Sharp error asymptotics for one retained Moore torsion return

[Shannon's Moore-bank proof](https://github.com/eliottcassidy2000/math/blob/0f342e29fced4546904b9aede74a3551b0a17081/research/shannon-moore-palette-full-return-torsion-index-identification.md) shows that the last return conditioned on the other faces being flat is distributed, up to conjugacy, as U_n^m for uniform U_n in S_n. Its k-th-root test has false acceptance tending to zero if k does not divide m. Here is the exact leading power and constant for that error. This is the error of the root-support test, not a claim about the optimal likelihood test or actual prime labels.

Fix positive integers m,k. Let P be the primes p for which v_p(k)>v_p(m), put q_p=p^(v_p(m)+1), and put
```
alpha = product_(p in P) (1 - 1/q_p).
```
If P is empty, the acceptance probability is 1. Otherwise it is asymptotic to C_(m,k) n^(alpha−1), with positive explicit C below. Raising the candidate exponent at an already deficient prime can change the constant but does not change the power of n. A new deficient prime does change the power.

[Kaczynski obtained the same leading equivalent and constant independently](https://github.com/eliottcassidy2000/math/blob/938c3a9daec8e91f9a1e28e7d6b3f925ebb34e26/research/moore-cross-power-root-test-sharp-rate.md), using a fractional moment of the correction. The coefficientwise bound below gives a quantitative remainder and also compares two constants strictly.

## Factor the cycle index by the lengths in the return

An input cycle of length L creates g_L=gcd(L,m) output cycles of length l=L/g_L. The classical [root criterion](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v9i1r3) requires the total output count at l to be divisible by D_l=product_(p divides l) p^v_p(k). Call L safe if D_l divides g_L. If p divides l, then v_p(L)>v_p(m) and v_p(g_L)=v_p(m), so L is safe exactly when no q_p divides L. The l-packets are disjoint, and each has at most m input lengths (all L=l d with d dividing m).

Let B_l be the unsafe lengths in that packet. The cycle-index generating function for the acceptance probability is A(z)R(z), where
```
A(z) = exp(sum_(L safe) z^L/L),
R(z) = product_(l >= 1) R_l(z),
R_l(z) = sum_(c_L >= 0 for L in B_l, D_l divides sum g_L c_L)
              product_(L in B_l) z^(L c_L)/(L^c_L c_L!).
```
Indeed safe input counts are unrestricted and have no effect on the packet congruence. Each unsafe packet sum starts with 1 and has no single-cycle contribution. The formula comes directly from the permutation weight product 1/(L^c_L c_L!). For example, for (m,k)=(2,4) the forbidden single lengths are multiples of four, and in each such length the number of cycles must be even. Thus R(z)=product_(j>=1) cosh(z^(4j)/(4j)). The same q_2=4 gives the same exponent 1/4 when comparing (6,12), but in that case R also groups different input lengths contributing to the same output length.

## The constant and the asymptotic

Write q_S=product_(p in S) q_p for subsets S of P, with q_empty=1. Inclusion-exclusion gives a finite product
```
A(z) = product_(S subset P) (1-z^q_S)^(-(-1)^|S|/q_S).
C_(m,k) = R(1) · product_(S subset P) q_S^(-(-1)^|S|/q_S) / Gamma(alpha).
```
The constant from A follows by expanding at 1 and using [coefficient transfer for finitely many algebraic-type singularities](https://doi.org/10.1137/0403019). For clarity, the exponent at a root of unity of order r dividing q_P is sum_(S: r divides q_S) (-1)^|S|/q_S. If r>1, let T be its nonempty prime support; the exponent is alpha·(-1)^|T|/product_(p in T)(q_p−1). It is strictly smaller than alpha: odd |T| gives a negative exponent, and even |T|≥2 has a denominator of at least 2 because distinct powers q_p cannot both be two. Thus the sole leading term is from z=1. In particular a_n=[z^n]A(z) is asymptotic to the displayed constant without R(1), times n^(alpha−1).

One cannot in general replace R(z) by its boundary value solely from convergence at 1. Here it works coefficientwise. Let S(z)=sum_l(R_l(z)−1), with nonnegative coefficients. A term of total degree n in R_l requires j=n/l integral and at least max(2,ceil(j/m)) cycles. The reciprocal length factors and the factorial denominators bound its coefficient by l^(-2)·sum_(t>=max(2,ceil(j/m))) m^t/t!. Summing over l dividing n gives [z^n]S=O(n^(-2)), since sum_j j² sum_(t>=max(2,ceil(j/m))) m^t/t! converges. Hence S(1)<infinity. Coefficientwise, R lies below exp(S). To bound a coefficient of S^h, at least one of its h indices is at least n/h, so the coefficient is at most O(h³ n^(-2) S(1)^(h−1)). Summing with weights 1/h! shows [z^n]R=O(n^(-2)). In the convolution with a_n, indices j≤n/2 give the factor R(1) by dominated convergence and a_(n−j)/a_n→1 for fixed j. The indices j>n/2 contribute O(n^(alpha−2)), using the bound on R and sum_(i≤n/2) a_i=O(n^alpha). This completes the sharp asymptotic.

**Remainder.** Every nonleading singular exponent is at most alpha/2: a positive one requires at least two different threshold primes, so its denominator is at least two. Thus the finite-product coefficient expansion above gives a_n=c n^(alpha−1)+O(n^(alpha/2−1)), where c=C_(m,k)/R(1). For j≤n/2, replacing (n−j)^(alpha−1) by n^(alpha−1) costs a relative O(j/n), by the mean value theorem. The sum of j[z^j]R(z) up to n/2 is O(log n); the already bounded large-j contribution is a relative O(n^(-1)). Hence the relative error in the full asymptotic is O(n^(-alpha/2)).

**Two distinct constants.** For (6,12), the unsafe lengths are again the multiples of four. For even output l with 3 not dividing l, the two unsafe lengths 2l and 6l share a packet and each contributes 2 modulo 4. The packet factor at 1 is cosh(1/(2l)+1/(6l)); other unsafe packets contain only one length and require even counts. For (2,4), all unsafe packets are singletons. Repacking the same unsafe lengths replaces cosh(a)cosh(b) with the strictly larger cosh(a+b) in the indicated pairs. The safe constant is the same, so C_(6,12)>C_(2,4), not merely a possibility of different constants.

For (2,4) the constant is 4^(1/4)·product_(j≥1) cosh(1/(4j))/Gamma(3/4). For (4,9) the exponent is 1/3, for (3,2) it is 1/2, and for (1,6) it is 2/3. When m=1 the formula recovers the usual fixed-k power-image exponent 1−phi(k)/k.

**Exact replay.** Independently enumerate partitions of 24 and sum permutation weights, or form each output packet and convolve its integer counts via binomial coefficients for assigning disjoint labels. Both methods give these accepting counts out of 24!, in (m,k,count) order:
```
2 4 335052908609590499328000
6 12 343670247522552158208000
4 9 225960522265801523200000
3 2 143227464596910402508800
1 6 61689270384069353625600
12 5 396094259666500058087424
```
The combinatorial conclusion applies to the finite palette observation. It neither proves prime adjacency nor identifies arithmetic descent.
