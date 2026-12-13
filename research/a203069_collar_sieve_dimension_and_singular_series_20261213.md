# The A203069 collar filter has three sieve dimensions

Starting from the exact [fourth double-miss criterion](https://github.com/eliottcassidy2000/math/blob/543ab9c57ea63aa0c87669cf22af9dc825bf72e5/research/a203069_fourth_double_miss_and_collar_asymmetry_20261213.md) and the [labeled two-collar wheel](https://github.com/eliottcassidy2000/math/commit/11fd04679fc033bc7e33b3aaeacece487f5850dc), compare nested sieve searches in which a collar has not yet acquired a small-prime certificate. Only the last paragraph concerns actually prime cores.

Let A={−30,−28,−24,−18,−16,−10,−6,−4,0,6,12}. For a shift set H let δ_H(z)=∏_{p≤z}(1−ν_p(H)/p), the exact proportion of the z-wheel passing all tests from H. A center is drawn uniformly after filtering by A. Write U_i for the event that collar i (i=36,34) has no divisor p≤z; define H_i=A∪{−i} and H_*=A∪{−36,−34}. Exact CRT gives P(U_i)=δ_{H_i}/δ_A and P(U_36∩U_34)=δ_{H_*}/δ_A. The restriction x≡47 mod 210 is automatic on these wheels for z≥7.

By [Mertens' product theorem](https://terrytao.wordpress.com/2014/11/23/254a-notes-1-elementary-multiplicative-number-theory/), with a_H=e^(−γ(|H|−11)) S(H)/S(A) and S the usual singular series,
- P(U_i) ∼ a_{H_i}/log z;
- P(U_36∩U_34) ∼ a_{H_*}/(log z)^2;
- P(exactly one needs a certificate) ∼ (a_{H_36}+a_{H_34})/log z.

Numerically these coefficients are about 1.38743, 1.17721 and 1.18084 for the two singles and the joint, respectively (Euler products through 10^6, not rigorous rounding intervals). Thus the normalized mixed survival tends to S(H_*)S(A)/(S(H_36)S(H_34))≈0.72298, strictly between zero and one. The local mixed factor is 1−1/(n_p−1)^2 when *both* collar roots are legal and 1 otherwise, with n_p=p−ν_p(A). Indeed the roots are distinct at each relevant prime, and both tests take one spot out of the same n_p legal spots. In particular the covariance itself is asymptotic to about −0.4524/(log z)^2. A single pooled report preserves the leading unresolved mass but loses the first mixed term.

These are also unconditional laws for integer centers uniformly in [1,X] at the growing cutoff z=⌊√log X⌋. Count by complete CRT periods modulo P=∏_{p≤z}p and one tail; each event has count Xδ_H+O(P), and P≤z^z=X^o(1). For each of the shift sets the main term is asymptotic to a positive constant times X/(log z)^|H|, so the same conditional probabilities and constants follow. This yields sieve dimensions 11 for the core, 12 for a named unresolved collar, and 13 for the doubly unresolved branch. The co-dimension two branch is genuinely smaller, not the square of an independent cut.

For actual prime cores, the identical constant ratios reappear under Hardy–Littlewood, with the cutoff log z replaced by log X **and without** the Mertens e^(−γ) per added prime variable. In particular the same mixed coefficient 0.72298… describes the conditional relative density for both collars prime, but the integer-wheel theorem does not prove this prime-pattern claim. The distinction between the marginal normalization and the mixed interaction is exact.
