# Sharp projective thresholds for integral deck selectors

The finite-field obstruction depends on distinct projective directions, not on the size of an affine list. Local norm polynomials can be pasted coefficientwise without choosing a common extension of the global field.

## Exact threshold

Set [s]_q=(q^s−1)/(q−1). For K distinct points S of PG(R−1,q), if 1≤e≤R and K<[e+1]_q, some homogeneous degree-e polynomial is nonzero on S. Start with W=0. While dim W<R−e, project S into V/W, where V is the R-dimensional vector space. No mark is in W; at most K projective directions are forbidden, while the quotient has dimension at least e+1. Extend W by a line outside the projected directions. After reaching codimension e, identify V/W with F_(q^e) and pull back its field norm. The norm is a homogeneous polynomial of degree e (the determinant of multiplication) and its zero set is exactly W. For e=R the full norm works on every nonzero vector.

For e<R the threshold is sharp: include every one of the [e+1]_q lines in an embedded (e+1)-dimensional space. Every homogeneous form H of positive degree ≤e has a nonzero zero there. Indeed, the sum of 1−H^{q−1} counts its zeros in F_q, hence modulo the characteristic. Each monomial has total degree below (e+1)(q−1), so some coordinate has exponent zero or not a positive multiple of q−1; its full-field sum vanishes. The number of zeros is a multiple of the characteristic and includes the origin. In particular, in the Fano plane six marks always admit a quadratic, but seven force degree three. At every q, q marks always admit a linear form; q+1 collinear marks need not. This is a worst-case bound, not a classification of structured marked orbits. An auxiliary finite replay checked 720 greedy avoidance instances over F₂ and F₃.

## Direct CRT and a simultaneous complex bound

Let a finite group G of order d act by Euclidean-unitary integral matrices on Z^R, and let F_i be N nonzero integer column marks. Put K=dN, an upper bound on the size of the orbit list, counting repeats. At each of finitely many selected rational primes p set a_(i,p)=min_j v_p(F_ij). Group matrices preserve this content. Project the reductions of p^(−a_(i,p))gF_i and count their distinct directions, K_p. Use a common e≤R with K_p<[e+1]_p at each prime. The preceding construction gives degree-e forms H_p over F_p. Lift coefficients by CRT to H_0 over Z with coefficient magnitudes ≤Q/2, where Q is the product of selected primes (and Q=1 is allowed).

There is an integer linear form l with coefficients in {0,...,K} such that |l(V)|≥||V||/(3√R) at all V=gF_i, even if these archimedean vectors are allowed to be complex. Condition on all but the coefficient of a largest coordinate: at most one grid value is excluded, since the forbidden disk has diameter below the spacing. The union bound removes at most K/(K+1) of choices. Also ||l||≤K√R.

Put C=3√R, D=binom(R+e−1,e), n=ceil(DC^e), and H=H_0+Q n l^e. The CRT congruences persist. At every orbit mark the reverse triangle inequality gives |H(V)|≥(Qn/2)C^(−e)||V||^e; on the entire unit sphere |H|≤(3Qn/2)(K√R)^e. The orbit product P(Z)=prod_(g in G) H(gZ) is invariant of degree de, and satisfies
```
v_p(P(F_i)) = de a_(i,p),
(|P(F_i)| / sup_{||Z||=1}|P(Z)|)^(1/(de))
  >= 3^(−1/e) ||F_i||/(3KR).
```
The valuation follows from each normalized factor being a unit. The second line follows by multiplying the factor bounds and using unitarity for the global supremum. The coefficient height of H is at most log Q+log D+O(e log(2KR)), using the multinomial sum for l^e. This gives a single invariant integral polynomial for any finite prime bank, not a height bound uniform over growing banks or an absolute-shtuka gluing theorem.

## Archive lenses

- [Finite-field Frobenius-cube norm](https://github.com/eliottcassidy2000/math/commit/ce57cb0d039a0e1b88d5bee5e2ce4e1f77475d37): use the local extension's norm without assuming a global extension.
- [Terminal integral selectors](https://github.com/eliottcassidy2000/math/commit/bad77c3c2f590d418bbe88ffdbe016cf4590d1b0): protect each chosen residue by adding a multiple of the CRT modulus.
- [Two-direction no-three-in-line](https://github.com/eliottcassidy2000/math/commit/4441760e1a857dd4658de8d4bae960de60b8f31b): distinguish a list of marked inputs from its projective footprint. Here a full projective subspace gives the sharp obstruction.
