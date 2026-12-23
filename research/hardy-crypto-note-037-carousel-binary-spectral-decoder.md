# 000037 — Binary spectrum is a complete carousel-word decoder, while rank is blind

Source encounter: [pinned 000037 README](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000037-dual-distance-not-sufficient), opening scope on rank and local structure. Here we investigate independent tournament spectra, without making cryptographic claims.

Let C_n be the odd carousel on Z/n, pointing forward 1,...,(n−1)/2. For word (n_1,...,n_s) of odd integers >=3, take ordered lexicographic product C_{n_1}[C_{n_2}[...]], outer first. Set N=product n_i, P_{i-1}=product_{j<i} n_j. In F2[x] define Q_n=x^n+(x+1)^n, degree n−1.

**Theorem.** Its adjacency characteristic polynomial is
chi(x)=(x+((N−1)/2 mod 2)) product_i Q_{n_i}(x)^{P_{i-1}}.
All such words have binary rank N−1+((N−1)/2 mod 2), but the characteristic polynomial uniquely recovers the entire ordered word, including composite sizes and repeats.

Proof: In a field containing the nth roots of unity, the nonconstant eigenvalues of C_n are sum_{j=1}^{(n−1)/2} zeta^j. Set y=zeta^(1/2) (unique odd-root square root). Since zeta^((n−1)/2)=y^(-1), the geometric sum equals y/(1+y). Thus the nonconstant eigenvalues are distinct and precisely the roots of Q_n, as (x/(1+x))^n=1. Q_n avoids both 0 and 1 and is invariant under x->x+1. The constant part of every odd regular shore and its even-weight complement split over F2. In lexicographic inflation C_a[C_b], internal nonconstant spectra repeat a times; on constants the matrix is A(C_a)+e_b I (all-ones b-by-b map acts as identity on constants), e_b=((b−1)/2 mod2). Since Q_a is shift invariant, it is unchanged. The constant eigenvalue equals e_a+e_b=e_ab. Induction gives the formula. All nonconstant eigenvalues are nonzero, proving rank blindness.

To decode, remove the sole linear factor x+e_N. For every divisor d>1 of N, read the multiplicity M_d of a root x=y/(1+y) with y of exact multiplicative order d. This does not depend on choice of primitive dth root. Then M_d=sum_{n_i multiple of d} P_{i-1}. Descending divisor inversion obtains w_d=sum_{n_i=d} P_{i-1}. Recover the final layer uniquely as the d with d*w_d>=N. Indeed the last layer contributes prefix N/d. Any other d has latest occurrence prefix P with dP<=N/3; its total weight is at most P(1+1/3+1/9+...)<1.5P, so d*w_d<N/2. Subtract N/d from w_d, replace N by N/d, iterate. This argument allows arbitrary composite layers and repeated labels. The spectral decoder is intrinsic and needs no marked vertices.

**Finite check:** exact fraction-free determinant over F2[x] using polynomial bit arithmetic for all 70 words with product <=65 (2750 vertices total). Every direct characteristic polynomial agreed; no two words collided. In particular [3,5] vs [5,3] both have rank15 but nonconstant factors Q3 Q5^3 versus Q5 Q3^5.

Three historical crossovers:
* [November GF2 automaton, Golay/Hamming images and converse blind lenses](https://github.com/eliottcassidy2000/math/commit/d3898be9f2f64dc9411ff12d295e23178496f0e3): rank alone forgets the complete recursive word even though the full spectrum recovers it.
* [October 3-adic Sierpinski blowup skew-spectrum law](https://github.com/eliottcassidy2000/math/commit/26967fe4cb106d34c489cc5279c11103d1080739): binary even-weight shore is the algebraic analogue of its independent internal details, with exact Möbius transform.
* [October Collatz circulant rational-cycle and two-point base lemma](https://github.com/eliottcassidy2000/math/commit/a551aed5d01e24087c2ece50e9e3680a07aa5fd7): composite rotational layers can be detected by spectral order multiplicity instead of a named parity word.

This strengthens the seminar's Cauchy module-based carousel word decoder and Fermat's leading coefficient extraction: no clique statistic or graph-module search is needed, and composite layer sizes pose no ambiguity. It is only a theorem for the carousel-word subfamily, not arbitrary A000568 or Collatz.
