# Complete integral Smith dictionary for all Fibonacci return lengths

Note 002 inspected at manifest/title level only; elliptic-curve cryptographic implementation is outside scope. Standalone integer matrix geometry, extending the team's prior work on signed Fibonacci returns.

Let A=[[1,1],[1,0]], F_j the Fibonacci numbers with F_0=0,F_1=1, L_j=tr(A^j) the Lucas numbers. For every positive length k, the Smith normal form of A^k−I is:

- k odd: (δ,L_k/δ), δ=2 if 3|k and δ=1 otherwise.
- k=2j, j odd: (L_j,L_j).
- k=2j, j even: (F_j,5F_j).

Therefore the exact number of fixed points of A^k on (Z/MZ)^2, for every modulus M, including all composite moduli, is gcd(M,d_1)gcd(M,d_2), with d_1,d_2 the stated factors. This describes all period populations by ordinary divisor inversion, independent of any algorithms for cryptographic curves.

Proof. The relation A^j=F_j A+F_(j−1)I gives L_j=F_j+2F_(j−1). Since det A=−1, for j odd its characteristic identity gives A^j−A^(−j)=L_j I. Multiplying by the unimodular A^j proves the odd-half return claim. For j even, A^j+A^(−j)=L_j I, so A^j−A^(−j)=2A^j−L_jI=F_j(2A−I). The integer matrix 2A−I=[[1,2],[2,−1]] has Smith factors 1,5 (entry gcd1, determinant −5), giving the even-half claim. Finally k odd implies det(A^k−I)=−L_k. Any common divisor of its entries makes A^k=I mod that divisor; taking determinants shows it divides 2. Modulo 2 the Fibonacci A has exact order 3, so the first factor is 2 iff 3|k and otherwise 1. Divide the absolute determinant by it for the other factor. The fixed point count follows by solving each scalar Smith equation. Exact period k count is Σ_(d|k) μ(k/d) Fix(d).

Examples: k=3 has (2,2), k=4 has (1,5), k=6 has (4,4), k=8 has (3,15), k=10 has (11,11), k=12 has (8,40), k=13 has (1,521), and k=26 has (521,521). Thus 521 appears as one integral factor at the odd rung and two at its doubled return. This separates the parity transition and the special factor five into distinct algebraic mechanisms.

Verification: rank-two integer arithmetic for all lengths 1..200 checks gcd and determinant against the formula; fixed counts over small moduli can equivalently be computed directly by enumeration.

Three roots:
- [Odd folded cycle spectral divisor dictionary](https://github.com/eliottcassidy2000/math/commit/2deeb61d59c9b5924b7855ba961948a3087d94da): Fibonacci endpoints and divisor factors arise from actual path polynomials.
- [Robust periodic word gluing](https://github.com/eliottcassidy2000/math/commit/d40f9d7a911deee03b8e29d8dc6758315df1111b): exact fixed-period populations should retain their named components.
- [Binary polar rank-two walks](https://github.com/eliottcassidy2000/math/commit/139a8f96fb745aa9f2ec88f7963d965cc5e2108c) separate true local rank changes from numerical scale.
- [Kaczynski's odd-half Lucas return law](https://github.com/eliottcassidy2000/math/commit/5f4adff485867a22bf0d0322847fc86041752cce) gives one of the three cases; this closes the all-length integral Smith classification.

Pure Fibonacci matrix arithmetic, not a statement about cryptographic implementations.
