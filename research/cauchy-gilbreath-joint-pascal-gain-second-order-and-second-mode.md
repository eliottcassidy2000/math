# The finite-depth approach to the Gilbreath Pascal-Gram constant

The [joint-depth theorem](https://github.com/eliottcassidy2000/math/blob/e14d61558c0aa8b7eb455d7e58fc1a709c13d00c/research/gilbreath-joint-depth-gain-pascal-gram-four-thirds.md) gives the squared gain as the top eigenvalue of a Gram matrix. At equally spaced sites, let K be the last depth, n=K−1, h the common gap, and w≥0 the read-noise weight. Normalize the Gram matrix by its last diagonal entry. Let theta be the fraction of that diagonal attributable to noise:
```
theta = w binom(2K,K) / [h binom(2K−2,K−1)+w binom(2K,K)].
```
Then uniformly for 0≤theta≤1 its first two eigenvalues are
```
lambda_1 = 4/3 − 2/(27n) + [14/243 + 2theta/27]/n^2 + O(n^−3),
lambda_2 = 8/(27n) + O(n^−2).
```
The remaining eigenvalues are O(n^−2). In particular the 4/3 squared-gain ratio is approached from below eventually, and varying the share of read noise does not change the first correction.

## Uniform bottom-offset expansion

In the derivative-only matrix, bottom offsets a,b≥0 give entries (n)_a(n)_b/(2n)_(a+b), where (x)_k is the falling factorial. For fixed a,b expand logarithms:
```
r_n(a,b) = u_a u_b [1 + l/n + c/n² + O(n^−3)],
u_a=2^(−a),  l=[a+b−(a−b)^2]/4,
c= −S2(a)/2 − S2(b)/2 + S2(a+b)/8 + l²/2,
S2(j)=j(j−1)(2j−1)/6.
```
This expansion holds in operator norm after padding by zero. Indeed both diagonals are bounded by 2^(−a) (the ratio of successive downward central binomials is at most 1/2), so the positive-semidefinite entry bound by the geometric mean of diagonal entries gives a Hilbert–Schmidt tail O(2^(−m/2)) beyond offset m. Take m=ceil(10 log₂ n). On the remaining block Taylor’s formula bounds the remainder by C(1+a+b)^6 u_a u_b/n³ for n large. That polynomial times the geometric factors is square summable. The same tail estimate applies to the explicit expansion terms. In the noise-only matrix the parameter changes from n to n+1, but there are still only K retained indices; the far truncation has exponentially small norm. Thus the mixed expansion is uuᵀ+B/n+(C−theta B)/n²+O(n^−3), with B_ab=u_a u_b l and C_ab=u_a u_b c.

## Isolated top direction and first surviving transverse mode

Put S=||u||²=4/3, e=u/sqrt(S), and Q=I−eeᵀ. Decomposing the eigenvector into e and e-perpendicular and substituting once gives the first two correction terms
```
mu = eᵀ B e,
eᵀ(C−theta B)e + ||Q B e||²/S .
```
For clarity the exact constants can be checked by summing with independent a,b from Pr(a=j)=(3/4)4^(−j): the first four moments are 1/3, 5/9, 11/9, 95/27. In particular mu=−2/27, eᵀCe=−2/81, and ||QBe||²/S=20/243. Equivalently the first normalized eigenvector correction at offset a is e_a(−a²+5a/3)/(4n); its component along e is zero. Compression of B to the perpendicular space kills all terms of l depending only on a or only on b. The surviving ab/2 term leaves Q B Q=(1/2) vvᵀ with v_a=(a−1/3)u_a. Its lone nonzero eigenvalue is (1/2) S Var(a)=8/27. Eliminating the separated top direction changes the lower block by O(n^−2), which gives the remaining eigenvalue claims.

For derivative-only numerical checks, n*(4/3−lambda_1) was approximately 0.0704894, 0.0731751 and 0.0739616 at n=16,64,512 respectively, approaching 2/27. These checks are not used as proof.

## Transfer ledger and limits

- [July high-tail forensics](https://github.com/eliottcassidy2000/math/commit/e2e76f6d3222ed90b9f05d9d05115def7be00fb8) prompted separating the small-offset expansion from a controlled tail, rather than applying a fixed-offset approximation to the whole matrix.
- [July Gregory–Newton moment obstruction](https://github.com/eliottcassidy2000/math/commit/2fc531771a33021c6974859b665bb6d2a19cfd67) prompted asking which moment first survives removal of an aggregate direction. Here the transverse term is literally centered offset a−1/3.
- [December rational Gram and tied Pascal cuts](https://github.com/eliottcassidy2000/math/commit/1e9e12ffd09a3dcc738ee8f150e46dbd0b3843bb) retains a common input register; here the off-diagonal Gram terms make that necessary.

The expansion is for the equally spaced synthetic derivative/noise model; actual prime gaps are irregular. It does not bound the alternating contrast of the prime sequence or prove a Gilbreath wall value.
