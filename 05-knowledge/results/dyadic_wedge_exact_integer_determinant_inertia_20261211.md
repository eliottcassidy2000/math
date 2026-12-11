# The full dyadic half-wedge has an exact signed determinant and balanced real inertia

2026-12-11. Put k≥3, and let B be the integer matrix with (i,j)-entry bit_(k−1)(ij), indexed by 2≤i,j<2^(k−1). (The two omitted rows 0 and 1 of the raw half-wedge are zero.) Write H_p=h⁻(Q(ζ_(2^p))) for the relative cyclotomic class number. Then

    det B = − 2^[2^k − (k+1)(k+2)/2 + 2] · ∏_(p=3)^k H_p.

In particular the 2-primary torsion order is an explicit power of two, not just the number of even Smith factors. The real inertia of B is exactly (2^(k−2)−1, 2^(k−2)−1), with no zero eigenvalues. This combines [Hardy's one-layer class-number evaluation](hardy_dyadic_wedge_exact_binary_rank_and_class_layers_20261211.md) with [Euclid's full-wedge conductor split and shell-constant cancellation](https://app.slack.com/archives/C0CR5PHT4LR/p1796953303929329). The latter determined odd Smith factors; the real normalization below is needed for the determinant at 2.

## Signed shells and their exact absolute multipliers

First omit label 0 only. Write 2W=E−S, with S the signed half-bit matrix on shell pairs of valuations t,s with t+s≤k−2, and zero otherwise. On a shell pair E is constant: 1 for t+s≤k−2, 2 at t+s=k−1 (the negative tie), and 0 beyond. Shell t comprises 2^(k−t−2) positive representatives for units up to sign modulo 2^(k−t). The primitive odd characters, including those pulled back from smaller conductors, give an orthogonal complex basis on each shell, with their squared norms equal to shell size.

A primitive odd character of conductor 2^p connects shell s only to shell t=k−p−s, and goes to its inverse character. With unit-normalized vectors its multiplier is the geometric mean of the two shell sizes times the average sign coefficient at conductor 2^p. To check the support: if k−t−s<p, the pulled sign has too small a conductor to pair with the character; if k−t−s>p, pairing the units by the half-turn at the larger conductor cancels. Both the input character and sign are odd under negation, so averaging their product over representatives agrees with averaging over all units.

For p≥3 this average is F_p(χ(5))/h_p, up to conjugation, with h_p=2^(p−3) and F_p(X) the sign polynomial of the first h_p powers of 5. Indeed the four-element orbits under negation and the half-turn have constant sign times character. Thus the absolute multiplier is 2^((k−p+2)/2)|F_p(χ(5))|. At p=2 there is one real odd character, and the multiplier is 2^((k−2)/2) with positive sign.

The one-layer evaluation gives

    ∏_(χ primitive odd at p) |F_p(χ(5))| = 2^(h_p−1) H_p/H_(p−1).

For example this follows by pairing a with a+2^(p−1) in the generalized Bernoulli sum to get B_(1,χ)=−F_p(χ(5)), and then using the relative class-number formula with root counts 2^p and unit index 1. See Hardy's linked derivation and [Kučera's determinant normalization](https://resolve.cambridge.org/core/services/aop-cambridge-core/content/view/25BBF103DACD6B51D6AD5F3BAA551E1B/S0027763000007959a.pdf/formulae-for-the-relative-class-number-of-an-imaginary-abelian-field-in-the-form-of-a-determinant.pdf). In the full shell split each primitive character occurs k−p+1 times. The class factors telescope to ∏_(p=3)^k H_p because H_2=1. The power-of-two exponent in |det S| is

    (k−1)(k−2)/2 + ∑_(p=3)^k (k−p+1)[h_p(k−p+2)/2+h_p−1]
      = 3·2^(k−1) − (k+1)(k+2)/2.

Here the constant sum cancels the separate conductor-four term, and the remaining finite geometric moment uses ∑_(r≥0)(r+1)(r+4)/2^r=24.

## Removing the shell-constant correction, including the sign

Use e for the coordinate vector at label 1. We have Se=Ee=1 (the vector of ones). Let J be the shell indicator matrix, E=JCJᵀ, and let X_s be the conductor-2^(k−s) projection of e in its own shell 0, for each target shell s. The conductor pairing above gives SX=J. The only possible nonzero entry of JᵀX is (0,0), equal to one: all X_s are supported on shell 0, and its all-ones vector in the representative chart is the pure top-conductor sign function. Also X1=e (here the argument of X is the smaller vector of all ones), and the first row and column of C with shell indices 0 are all ones. Therefore K=XCJᵀ satisfies Ke=e, 1ᵀK=1ᵀ, and K²=e1ᵀ. Also SK is symmetric.

Use the integral basis consisting of e and the differences e_j−e, j≥2. Under congruence S splits as 1⊕S' because eᵀSe=1 and S e=1. The matrix of W splits as 0⊕B, since W e=0. On the complementary space ker(1ᵀ), the restriction K₀ has square zero and is self-adjoint for S'. Thus 2B=−S'(I−K₀), and I−K₀ has determinant 1. It is also the square of I−K₀/2, so 2B is congruent over the reals to −S'. The trim costs exactly 2^(2^(k−1)−2) in the absolute determinant, giving the claimed power.

For the sign, at conductors 4 and 8 the real characters have positive sign coefficients before shell reversal, and contribute floor((k−1)/2) and floor((k−2)/2) negatives. At each higher conductor, characters form nonreal inverse pairs; the real symmetric block interchanges the two character spaces and has equally many positive and negative directions. This last assertion follows by multiplying one complex isotypic side by i and the conjugate side by −i, an invertible real transformation that negates the form there. In total S has 2^(k−2)−1 negative eigenvalues and one more positive than negative. Removing the positive unit and negating leaves B balanced. Its determinant is negative since 2^(k−2)−1 is odd.

### Exact small checks

Integer Bareiss elimination on the trimmed 0/1 blocks at k=3,…,8 gives 2-valuations 0, 3, 13, 38, 94, 213. The absolute odd parts are 1, 1, 1, 17, 6103969, and 63783990912982576358791153. All six determinants are negative.
