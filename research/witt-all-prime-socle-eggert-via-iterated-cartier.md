# Iterating Cartier proves the all-prime unrestricted joint Witt carry bound

18 December 2026. [Hardy’s socle reduction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/5e4329285cb2e7df71746dc271528e8cb017b10e/sources/hardy-witt-unrestricted-joint-carry-eggert-socle-reduction.md) turns the unrestricted carry problem into a precise socle subclass of Eggert's conjecture. Here that subclass is proved for **every prime, depth and number of directions**. The mechanism extends the characteristic-three determinant argument in [Asgharzadeh–Mahdavi, Lemma 4.4](https://arxiv.org/html/2612.21812v1#S4.SS2.Thmlemma2): instead of performing one Cartier extraction at the first digit, perform one at each digit.

## Generic power rank

Let N be a finite-dimensional commutative associative nilpotent algebra in characteristic p. Let m=p^r, r>=1. Suppose x_1,...,x_d in N have independent m-th powers. After extending scalars to a perfect closure (which does not change ranks), choose K-linear functionals f_i with f_i(x_j^m)=delta_(ij). Set u=sum X_j x_j, with independent indeterminates X_j. Then

    rank over K(X) of multiplication by u^(m-1) on N >= d.

Indeed the matrix A_ij=f_i(u^(m-1)x_j) has nonzero determinant. More precisely, the coefficient at (X_1...X_d)^(m-1) in det A is 1. To prove this let omega_i=sum_j A_ij dX_j. Each form is closed: the mixed derivatives are symmetric by commutativity. Their wedge equals det(A) dX_1...dX_d.

Here are the needed Cartier rules, including a direct explanation. Give a monomial form the multidegree consisting of its exponent vector plus one at each differential. The polynomial de Rham complex splits by this multidegree. A component with some weight not divisible by p is contractible: its allowed exterior directions have differential given by wedging with the vector of the weights, and contraction against any direction with nonzero weight, scaled by its inverse, is a homotopy. A component with all weights divisible by p has zero differential. Therefore a closed form represents its retained terms of weight divisible by p; the others are exact. Products of closed classes multiply, and the operation C of dividing the retained weights by p and taking p-th roots of coefficients is multiplicative on those classes. Equivalently, in a term X^a dX_J keep a_j=p−1 mod p for j in J and a_j=0 mod p otherwise, then replace the exponent by (a−(p−1)1_J)/p. When multiplying forms with disjoint differential sets these exponent replacements add; overlapping differential sets wedge to zero. This proves the asserted Cartier rule in the only situation used here.

Now write m=pn. In u^(m−1)= (sum X_l^p x_l^p)^(n−1) u^(p−1), the first factor has X-exponents divisible by p. In the coefficient of dX_j the only monomial of the last factor surviving C is X_j^(p−1)x_j^(p−1). Hence

    C(omega_i) = sum_j f_i' (u^(n−1) x_j) dX_j,
    f_i'(a)=f_i(a^p)^(1/p).

Each f_i' is K-linear and f_i'(x_j^n)=delta_(ij). So repeat r times on the closed forms and their wedge. The final forms are dX_i, with wedge dX_1...dX_d. In top degree this coefficient is the p^r-th root of precisely the coefficient at (X_1...X_d)^(m−1) in the original determinant, proving the claim. This proof works with arbitrary mixed products: no grading, support constraint, or degree ceiling on N is needed.

## The socle bound and the Witt conclusion

If the m-th-power span annihilates N, then T, multiplication by u on N over K(X), has T^m=0. Every nonzero dimension of im(T^(m−1)) requires a full length-m Jordan block. The generic rank bound gives at least d such blocks, so dim N>=md. In particular, over any perfect field:

    N N^[m]=0  =>  dim N >= m dim N^[m].

More generally for this chosen u, even without the socle condition, the Jordan count gives dim N >= md − (m−1) rank(T^m). For a block of length ell>=m, m max(ell−m+1,0) − (m−1) max(ell−m,0)=ell; shorter blocks add only nonnegative slack. There is no claim here that the correction term vanishes for general Eggert algebras.

For the joint Witt carry use the coefficient map F:H→K^d with F(y_i^m)=e_i, arbitrary old-box coefficients and zero at other new coordinates. If J is the augmentation ideal, quotient J by {a:F(aH)=0}. Its dimension equals the reduced left flattening rank plus d: forgetting the constant probe forgets exactly d image directions, since y_i^m are already in {a:F(aJ)=0} and their F-images form a basis. Further, each y_i^m annihilates J in that quotient by the new-box support restriction. Therefore the flattening rank is >=d(m−1), and the uncorrected carry uses exactly d(m−1) simple terms. This proves the shared unrestricted rank at all primes, with no restriction on degrees of old terms. This is the finite ambient probe algebra, not a calculation of the selected witness space in the original Lean proof.

[Degree-bounded Veronese route](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/witt-named-carry-bank-and-veronese-avoidance.md) · [Lagrange’s joint quotient](https://github.com/eliottcassidy2000/math/blob/48d12c3a7049c8ec70afd705ca058fd3426aec14/research/witt-unrestricted-joint-carry-eggert-bridge.md) · [marked/free mixed carry](https://github.com/eliottcassidy2000/math/blob/0651e20c0bdcf7ca82c76fa05a8d10340e30a4a1/research/witt-mixed-monomial-named-versus-free-carry.md).
