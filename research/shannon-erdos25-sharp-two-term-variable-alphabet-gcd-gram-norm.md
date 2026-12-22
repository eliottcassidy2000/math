# Erdős #25 spectral packet gate: sharp two-term Gram norm for all bounded breadths

This extends [Euler's one-prime leading norm](https://github.com/eliottcassidy2000/math/blob/9e786c3bbde765edacef0e8cc5bd12e7bc471ffb/research/euler-erdos25-one-prime-gram-rank-one-sharp-slope.md) and [the variable-alphabet weighted Schur bound](https://github.com/eliottcassidy2000/math/blob/1888abe82ce94668e9638237b743306d5e104660/research/erdos25-variable-support-summable-alphabet-weighted-gram.md). Here the leading coefficient and first correction are both sharp at every fixed maximum prime breadth r, with arbitrary exponents. It is a Gram norm result, not a claim about sharp cover distortion or unrestricted #25.

Let P be a finite set of actual distinct primes, s_p=1/(p-1), S=sum s_p. Consider arbitrary finite packets of pairwise distinct moduli whose prime support lies in P and has size <=r. Their normalized residue-indicator Gram entries are gcd(b_i,b_j)/sqrt(b_i b_j) on compatible pairs, zero otherwise. The supremum of the operator norms over such packets equals the norm of the full aligned GCD kernel on all exponent vectors with support size <=r. Indeed aligning residues maximizes every nonnegative entry, the compatible matrix is PSD, and finite aligned submatrices realize the lower supremum by density. Let G_r(P) denote that full norm, allowing modulus 1 initially.

**Theorem.** Write A_j(P)=sum_{i=0}^j e_i((s_p)_{p in P}) with e_i the elementary symmetric polynomial. Put K=3+2sqrt(2). Then

    A_r(P) <= G_r(P) <= sum_{j=0}^r binom(r,j) K^j A_(r-j)(P).

Uniformly over finite prime alphabets with S tending to infinity, for each fixed r>=1,

    G_r(P) = S^r/r! + (r+1) S^(r-1)/(r-1)! + O_r(S^(r-2)).

For r=1 the error is O(1/S); if modulus 1 is disallowed, the second constant is 1 rather than 2. For r>=2 disallowing modulus 1 leaves the displayed two terms unchanged. Hence S<infinity is necessary and sufficient for a uniform Gram norm bound over all breadth-r packets in an infinite alphabet. The [dual-cover estimate](https://github.com/eliottcassidy2000/math/blob/2752c83a9d2cb2c5094dff6c0b9b42f67b27da08/research/shannon-erdos25-spectral-cover-multi-tower-fixed-alphabet.md) transfers the upper bound to cover distortion, but sharpness is only asserted for the norm.

## 1. Rank-one expansion of the actual tensor

For one prime p let T_p(a,b)=p^(-|a-b|/2), a,b>=0, and u_p(a)=p^(-a/2). Then

    T_p = u_p u_p^t + V_p,
    V_p(a,b) = (1-1/p) sum_{h=1}^{min(a,b)} p^(-(a+b-2h)/2).

Thus V_p is PSD, supported on positive-positive exponent entries, and ||V_p||<=||T_p||<=K by its geometric row-sum bound. The aligned GCD matrix is the tensor product of T_p compressed to the coordinate addresses of breadth <=r. Expand the product over subsets J of primes taking V_p, with rank-one u_p u_p^t at every other coordinate. All terms PSD. The empty J term is uu^t, where u(a)=prod_p p^(-a_p/2), and ||u||² on the compressed space is exactly A_r(P).

A term with |J|=j>0 is supported on addresses containing J; there its remaining factor is the rank-one vector on addresses of breadth <=r-j over P minus J, with squared norm A_(r-j)(P minus J). Its operator norm is thus <=K^j A_(r-j)(P). Crucially each exponent address of breadth <=r lies in at most binom(r,j) support sets J. Summing its projected squared-mass charges therefore gives a norm at most binom(r,j) K^j A_(r-j)(P) for the ENTIRE j-th layer. This avoids any growth factor from the number of prime coordinates. Summing layers proves the first inequality and existence of the bounded operator on the countable exponent space by finite truncation.

This is an exact "named overlap rank" decomposition, not an approximation of the GCD matrix by a scalar average.

## 2. The first correction from exactly one marked prime

Since the primes are distinct, sum s_p² is bounded by the convergent sum over all integers n>=2 of (n-1)^(-2), independent of P. Expansion of S^j counts each distinct j-tuple j! times and repeated indices contribute O_j(S^(j-2)), by charging a repeated pair to sum s_p². Hence for fixed j>=2, e_j=S^j/j!+O_j(S^(j-2)); e_1=S exactly. Consequently

    A_r = S^r/r! + S^(r-1)/(r-1)! + O_r(S^(r-2)).

Write G=uu^t+R with R PSD and ||R||=O_r(S^(r-1)). The rank-one perturbation formula gives

    ||G|| = A_r + (u^t R u)/A_r + O(||R||²/A_r),

as S→infinity. For completeness split the Hilbert space into span(u) and its orthogonal complement; the off-diagonal block has norm <=||R||, while the largest eigenvalue is >=A_r>2||R|| eventually. The Schur complement bounds the correction beyond the diagonal by 2||R||²/A_r. Equivalently use the variational inequality, which also applies in the infinite space.

All terms with at least two V factors cost O_r(S^(r-2)) in operator norm by the previous support-layer bound. For one marked prime p,

    u_(p,+)^t V_p u_(p,+)
      = sum_(a,b>=1) p^(-max(a,b)) - (sum_(a>=1) p^(-a))²
      = p^(-1)/(1-p^(-1))²
      = s_p(1+s_p).

Its contribution to u^t R u is exactly
    s_p(1+s_p) A_(r-1)(P minus {p})².
Since A_(r-1)(P minus {p})=S^(r-1)/(r-1)!+O_r(S^(r-2)) uniformly, and sum s_p(1+s_p)=S+O(1), this Rayleigh contribution divided by A_r is

    r S^(r-1)/(r-1)! + O_r(S^(r-2)).

Adding the two contributions proves the stated expansion. For r=1 the same calculation reads A_1=1+S and first correction (S+O(1))/(1+S)=1+O(1/S). Removing the modulus-1 address changes only A_r by -1, and has no effect on the exact one-mark numerator because every one-mark support already excludes it. Thus r=1 changes the second constant from 2 to 1 and higher r are unchanged through the displayed order.

The exponent-space version is useful because the bound depends on total reciprocal alphabet mass, not its size, deepest exponent, or number of rows. It closes sharp norm growth from the sparse alphabet case to dense prime alphabets. The optimal cover ratio may be much smaller (for example breadth one), so the result cannot be used to disprove rigidity when S diverges.

## Three archive routes

- [Fibonacci tape rank-one covariance correction](https://github.com/eliottcassidy2000/math/commit/3927613414678e71f12a3359d2e3f0e2f233adcf): isolate a rank-one carrier before summing the residual variance; here the empty prime mark is exactly that carrier.
- [Vieta/Schanuel elementary-symmetric prime arithmetic](https://github.com/eliottcassidy2000/math/commit/36c37e9666b2c6ba0646499c5e7bb7be1de744c4): retain actual elementary-symmetric prime weights. Here repeated-coordinate corrections are bounded by the square-sum and determine the next term.
- [Tensor-corner prime removal for general Schur radicals](https://github.com/eliottcassidy2000/math/commit/46e489afa1fd4349698a43190a595663713899f2): price a named tensor direction before adding the other dimensions; the binomial projection budget prevents a spurious alphabet-size factor.

This is a restricted spectral tool for #25. Its next use is to optimize actual weighted witnesses rather than apply a global norm when the alphabet diverges.
