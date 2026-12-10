# Four tetrahedra: a pointwise, convergent local product

December 10, 2026. The [five-term minor-arc result](pollock_five_growing_dyadic_phase_20261210.md) separates local coefficients from global support. For the stronger four-term target, a square-root complete-sum bound alone gives a harmonic prime error and does not justify the local product. The smooth cubic-threefold fibers fix this at all primes except those named by a simple target-dependent discriminant.

Put \(\Theta(v)=(v^3-v)/6\), and let \(\sigma_p(N)\) be the limiting normalized density for \(\sum_{i=1}^4\Theta(v_i)=N\) over \(\mathbf Z_p\). For every positive integer \(N\) the singular series converges absolutely, and for absolute \(c,C>0\),
\[
 c(\log\log(10N))^{-C}
 \ \le\ \prod_p\sigma_p(N)\
 \le\ c^{-1}(\log\log(10N))^{C}.
\]
Moreover, for any \(\delta,\epsilon>0\) with \(\delta<1/2\), the ordinary grouped singular-series expansion has tail
\[
 \sum_{q>Q}|A(q,N)|\ll_{\delta,\epsilon}N^\epsilon Q^{-1/2+\delta}.
\]
These are pointwise local estimates, not a four-summand theorem.

## The bad fibers

At \(p\ge5\), use \(g(v)=v^3-v\) and equation \(\sum g(v_i)=6N\). Compactify as the cubic threefold
\[
 \sum_{i=1}^4(v_i^3-v_i z^2)=6Nz^3
 \quad \text{in }\mathbf P^4.
\]
The infinity surface is Fermat cubic and smooth since \(p\ne3\); a point at infinity is also smooth on the threefold. Over the algebraic closure, an affine critical point has \(v_i=\pm1/\sqrt3\). Its critical value is \(-2h/(3\sqrt3)\) for \(h\in\{-4,-2,0,2,4\}\). Squaring, a bad prime must divide
\[
 D(N)=N(243N^2-4)(243N^2-16)\ne0 .
\]
These conditions are also sufficient for geometric singularity at \(p\ge5\), whether or not the relevant point is rational.

At a good prime the Weil bound for a smooth cubic threefold, with its only non-Tate cohomology in middle degree, gives \(1+p+p^2+p^3+O(p^{3/2})\) projective points. The infinity cubic surface has \(1+p^2+O(p)\) points. For the cohomological point-count inputs see [Debarre, Laface and Roulleau, *Lines on cubic hypersurfaces over finite fields*](https://arxiv.org/abs/1510.05803). Thus the affine count is \(p^3+O(p^{3/2})\). Every affine point is nonsingular and lifts with \(p^3\) choices per digit, so
\[
 \sigma_p(N)=1+O(p^{-3/2}),\qquad A(p^j,N)=0\ (j\ge2).
\]
Here \(A(p^j,N)\) is the primitive additive-character contribution at conductor \(p^j\); it equals the difference of the two successive normalized congruence counts.

## Uniform control on the bad primes

At any \(p\ge5\), \(g'(v)=3v^2-1\) has only simple roots. The prime Weil estimate and stationary phase modulo \(p^j\) give \(|\sum_{v\bmod p^j} e(ag(v)/p^j)|\le2p^{j/2}\) for \(p\nmid a\) (sum the last half of the digits first, and retain a middle quadratic Gauss sum if \(j\) is odd). The fourth power, summed over primitive numerators and normalized, gives \(|A(p^j,N)|\le16p^{-j}\). Thus even at the bad primes \(\sigma_p(N)=1+O(1/p)\) uniformly.

A nonsingular point exists at every \(p\ge5\), including the finitely many primes where \(1-O(1/p)\) is not yet useful. The image of \(g\) has at least \(\lceil p/3\rceil\) points. Three copies cover the field if \(p\equiv1\bmod3\) by Cauchy–Davenport. If \(p\equiv2\bmod3\), three copies miss at most one point; use two different rational image values from nonsingular fourth inputs, which suffice to cover the field. For \(p\ge11\) there are at least two such values because at most two are lost by deleting stationary inputs; at \(p=5\) there are no stationary inputs and the image contains \(0,1,4\). Thus every local density is positive, with a uniform positive lower bound at the finitely many small primes.

At \(2\), a Haar-uniform centered index gives the uniform distribution on \(\mathbf Z_2\) with probability \(1/2\) and the uniform distribution on \(4\mathbf Z_2\) with probability \(1/2\), by the permutation branches in the [five-term note](pollock_five_same_phase_20261210.md). Four convolutions give \(\sigma_2=15/16+\frac14\mathbf1_{4\mid N}\). At \(3\) the distribution is exactly uniform (each fixed first digit is a permutation branch), so \(\sigma_3=1\). At these primes the grouped expansion stabilizes, with no large-conductor terms.

## The pointwise product and tail

The good-prime errors are summable. For bad primes larger than an absolute cutoff, their logarithmic errors total at most a constant times \(\sum_{p\mid D(N)}1/p\). Split at \(\log(10|D(N)|)\). The small primes give at most \(\log\log\log(10|D(N)|)+O(1)\) by the reciprocal-prime estimate; the larger primes contribute \(O(1)\) by bounding their number via their product. Exponentiating gives the two stated logarithmic bounds, with the finitely many small factors absorbed.

For the tail, form the absolute Euler product with weight \(q^{1/2-\delta}\), using multiplicativity of the grouped coefficients. The good-prime factors are \(1+O(p^{-1-\delta})\). At bad primes the whole factor is \(1+O_\delta(p^{-1/2-\delta})\), and for any prescribed positive power \(e\) this is \(\le p^e\) at sufficiently large \(p\). The finite exceptional factors are uniformly bounded by the geometric local estimate. Hence the absolute weighted sum is \(O_{\delta,\epsilon}(N^\epsilon)\), since \(D(N)\) has polynomial size in \(N\). Rankin's inequality proves the transition at \(Q\).

Thus the four-variable arithmetic main term cannot disappear by a local obstruction, and the grouped series may be truncated with a uniform power saving. The substantive missing step remains a four-fold minor coefficient small enough compared with the \(N^{1/3}\)-scale major term.
