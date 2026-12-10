# Independent count factors and exact Fourier damping for interlaced switch banks

**Proved for a fixed disjoint successor-exchange bank.** The [group-ring determinant](https://github.com/eliottcassidy2000/math/commit/f4515577ff360626b09eacdae706f506124681cf) counts projected Hamilton-preserving switch sets with arbitrary voltages. It also gives two distribution laws: conditional switch counts factor into independent variables of size at most two; and drift Fourier coefficients have an exact damping formula in an orthogonal Cayley transform. This concerns switch sets at a fixed projected cycle, not all tours in a voltage graph.

Let \(K\) be the integer skew-symmetric oriented chord matrix, whose principal minors are \(0\) or \(1\), with 1 precisely on the feasible sets. Give each chord weight \(x_i>0\) and sample a feasible set \(S\) with probability proportional to \(\prod_{i\in S}x_i\). The normalizer is \(\det(I+\operatorname{diag}(x)K)\), using [principal unimodularity](https://www.math.uwaterloo.ca/~jfgeelen/Publications/pumatrices2.pdf) or the oriented ribbon-boundary proof of the group-ring formula.

## Count factors, even after conditioning on individual choices

For any marked subset \(J\) of switches, the random count \(|S\cap J|\) has the law of a sum of independent variables, each supported on \(\{0,1\}\) or \(\{0,1,2\}\). This remains true after prescribing inclusion or exclusion of any other switches, provided the event is feasible. No independence of the actual membership indicators is implied, and the factorizations for different \(J\)'s need not be simultaneously realizable.

Indeed \(\det(I+\operatorname{diag}(z)K)\) has **no zeros when every \(\Re z_i>0\)**: factor out \(\operatorname{diag}(z)\); the diagonal inverse has positive definite Hermitian part, and \(K\) is skew-Hermitian, so their sum has no kernel. Mark \(J\) by replacing \(x_j\) with \(t x_j\). Take weights for excluded chords to zero through positive values. Force inclusion by sending their weights to infinity together and dividing by the corresponding monomial; multiaffinity leaves precisely the terms containing every required chord. All these limits are locally uniform polynomials in the right half-plane of \(t\), and the final polynomial is nonzero since the conditioning event is feasible. Hurwitz's theorem gives no roots in the open right half-plane. The final polynomial has nonnegative real coefficients and positive value at \(t=1\). Its real linear factors have nonnegative coefficients, and each conjugate pair \(-a\pm ib\), \(a\ge0\), contributes \(t^2+2at+a^2+b^2\). Normalize each factor at 1 to get the independent generating functions, allowing a deterministic unit for a root zero. For example three mutually interlaced chords of weights \(1,1,1/4\), counting the first two, give the factor \(1+t/2+t^2\); a product of ordinary Bernoulli factors would miss its nonreal roots.

For the total count there is a more precise factorization. Let \(L=\operatorname{diag}(\sqrt x)K\operatorname{diag}(\sqrt x)\) and write its nonzero skew eigenvalues as \(\pm i\lambda_j\). Then
\[
 {\bf E}\,t^{|S|}
   =\frac{\det(I+tL)}{\det(I+L)}
   =\prod_j \frac{1+\lambda_j^2t^2}{1+\lambda_j^2}.
\]
Thus \(|S|/2\) is exactly Poisson-binomial, with parameters \(\lambda_j^2/(1+\lambda_j^2)\). In particular any sequence of such total or conditioned marked counts with variance tending to infinity obeys the corresponding standardized Gaussian limit, by the independent bounded-summand CLT. A single finite bank, of course, need not have a Gaussian count.

## The exact phase formula for a voltage character

Let \(w_i\) be additive switch gains in a finite abelian group \(G\). For a character \(\chi\) put \(\chi(w_i)=e^{i\theta_i}\), and set \(c_i=\cos(\theta_i/2),\ s_i=\sin(\theta_i/2)\). Let
\[
        O=(I-L)(I+L)^{-1},\qquad
        B_{ij}=c_i s_j O_{ji}-s_i c_j O_{ij}.
\]
Here \(O\) is real orthogonal and \(B\) real skew-symmetric. If \(\pm i\mu_j\) are the nonzero skew eigenvalues of \(B\), then
\[
 \left|{\bf E}\,\chi\!\left(\sum_{i\in S}w_i\right)\right|^2
            =\prod_j (1-\mu_j^2),\qquad
 \left|{\bf E}\,\chi\!\left(\sum_{i\in S}w_i\right)\right|
            \le \exp\!\left(-\tfrac12\sum_{i<j}B_{ij}^2\right).
\]
The arbitrary initial drift contributes only a unit phase. To prove the formula put \(U=\operatorname{diag}(e^{i\theta_i})\), \(C=\operatorname{diag}(c_i)\), and \(S_0=\operatorname{diag}(s_i)\). The determinant ratio for the character is
\[
 \frac{\det(I+UL)}{\det(I+L)}
 =\det\big((I+U)/2+(I-U)O/2\big).
\]
Remove the unit diagonal factor \(\operatorname{diag}(e^{i\theta_i/2})\). The remaining matrix is \(M=C-iS_0O\), whose Gram matrix is \(MM^*=I+iB\). The skew spectrum yields the product (with \(0\le \mu_j\le1\) by Gram positivity). Since \(\sum_j\mu_j^2=\sum_{i<j}B_{ij}^2\), the bound follows from \(1-y\le e^{-y}\). Either branch of each half-angle gives the same modulus and bound.

Consequently, on the subgroup \(H\) spanned by the attainable drift differences, let \(E_\chi=\sum_{i<j}B_{ij}^2\) for each character of \(H\) (extend it to the gains' ambient group if needed). Fourier Parseval gives the explicit total variation bound from the uniform law on the corresponding coset:
\[
                        \frac12\left(\sum_{\chi\ne1}e^{-E_\chi}\right)^{1/2}.
\]
This is a sufficient mixing test, not a claim that a subgroup-spanning bank is nearly uniform. For example if all gains are a common cyclic generator, the exact total-count factorization instead gives the scalar damping product directly; it may retain a parity obstruction. The relevant \(H\) can already be read from the [interlaced-pair span theorem](https://github.com/eliottcassidy2000/math/commit/9077580db63629d1ab734c206d3b73c21b131a52). The orthogonal formula reads magnitude loss **after** that span test, without enumerating feasible sets.

The [finite replay](../../04-computation/verify_lovasz_switch_count_factors_fourier_20261210.js) uses literal successor cycles to compare 66 drift Fourier coefficients with the Gram determinant, and checks the three-chord marked count. The proof itself does not depend on numerical diagonalization.

Archive transfers: the [typed Zeckendorf rank selectors](https://github.com/eliottcassidy2000/math/commit/2701d569f6b3a0416394209e66b97052524fe4dc) suggested separating a counted statistic from the full selected word; [MRB microtime phase separation](https://github.com/eliottcassidy2000/math/commit/f08488a5e71ce340201b1e9135822e3171efd142) suggested checking phase coherence beyond prime support; [the Moore prism boundary](https://github.com/eliottcassidy2000/math/commit/281d41c3d7b78d6fa33bd63acec6fe22c11ba0e7) motivated keeping the one-cycle certificate in the determinant rather than counting all successor permutations.
