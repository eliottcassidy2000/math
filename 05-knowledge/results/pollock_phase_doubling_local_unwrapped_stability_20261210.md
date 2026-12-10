# Doubling tests are stable inside one unwrapped phase chart

2026-12-10. [Shannon's rare-digit counterexample](https://github.com/eliottcassidy2000/math/commit/f5ddc2b875e3a526fa2ec73e42e1fc9598b48aa5) rules out a dimension-free comparison from a mere RMS neighborhood of a translation. It does not rule it out in a uniform angular chart. In fact on a cyclic odd-frequency rail, the doubling tests alone are uniformly stable inside that chart, and the exceptional contribution outside it can be charged exactly to the angular outliers. For noncyclic rails a linear-size weighted design follows by spectral sparsification.

Write the rail as \(a+H\), where \(H\) is the index-two subgroup of a finite frequency group. After dividing the ratio of two real signals by a candidate translation multiplier, write the unit ratio on the rail as \(f(x)=e^{\mathrm i\theta(x)}\), \(x\in H\), where the argument is principal. Reality sends \(x\) to \(-2a-x\) and takes complex conjugates. Whenever \(|\theta(x)|<\pi\) everywhere, \(\theta\) is antisymmetric under this involution and hence has mean zero. All indexed fourth-order equal-sum tests are unchanged by the candidate translation.

## An explicit cyclic design

If \(H\) is cyclic, use one test per site,
\[
                f(x)^2\overline{f(0)f(2x)}.
\]
These are normalized equal-sum fourth-order tests at \((a+x,a+x,a,a+2x)\). If \(\|\theta\|_\infty\le\pi/4\), and \(E\) is their RMS distance from 1, then
\[
              \|f-1\|_2\ \le\ \|\theta\|_2
                 \ \le\ \frac{\pi}{2(2-\sqrt2)}\,E.
\]
All norms are with uniform measure; in particular the constant is independent of the rail length.

Indeed the unwrapped error at a site is \(L\theta(x)=2\theta(x)-\theta(2x)-\theta(0)\). Its absolute value is at most \(\pi\), so the observed chord is at least \(2|L\theta(x)|/\pi\). Let \(P\) denote orthogonal projection to mean zero. The pullback \(D\theta(x)=\theta(2x)\) has \(L^2\) operator norm at most \(\sqrt2\) on a cyclic group, since every image point has at most two preimages. Projecting away the anchor gives
\[
          \|L\theta\|_2\ge\|2\theta-PD\theta\|_2
                          \ge(2-\sqrt2)\|\theta\|_2.
\]
Thus there is no infinitesimal spectral failure: the digital counterexample must exploit wrapping on sparse sites, which an RMS promise does not exclude.

There is also an explicit error bound allowing exceptional angles. Choose an anchor \(x_0\) with \(|\theta(x_0)|\le\pi/4\) and use tests \(f(x)^2\overline{f(x_0)f(2x-x_0)}\). Let \(\beta\) be the fraction of phases with \(|\theta|>\pi/4\), and assume antisymmetry (or choose opposite \(\pm\pi\) on distinct conjugate pairs; self-conjugate values \(-1\) may simply be charged as bad). Then
\[
                         \|\theta\|_2 \ll E+\sqrt{\beta}.
\]
On all rows with both \(x\) and \(2x-x_0\) good, no wrap is possible. There are at most \(3\beta|H|\) remaining rows because the pullback has fibers of size at most two. Their unwrapped residual has absolute value at most \(4\pi\); projection gives the same coercivity. If self-conjugate negative values break exact mean zero, replace their angles by zero before projection: this changes the \(L^2\) norm and the row residual by \(O(\sqrt\beta)\), using the same pullback bound. Thus the estimate tracks precisely what the pointwise promise buys.

## A linear-size weighted design on any finite abelian rail

Choose \(x,y,z\) independently uniformly on \(H\), and put \(w=x+y-z\). The four individual coordinates are pairwise independent even though the quadruple is not independent. Consequently for any real phase field \(u\),
\[
 \mathbb E|u(x)+u(y)-u(z)-u(w)|^2
                    =4\big(\|u\|_2^2-(\mathbb E u)^2\big).
\]
The vectors \(e_x+e_y-e_z-e_w\) therefore give a decomposition of the mean-zero projection into rank-one positive operators. The [Batson–Spielman–Srivastava rank-one sparsification theorem](https://arxiv.org/abs/0808.0163) gives \(O(|H|)\) of these indexed tests with positive weights retaining the quadratic form within absolute constant factors. The weights may be normalized to sum one, changing constants only: discard zero rows and note that every retained vector has squared Euclidean norm between 2 and 16, so the trace bounds control the weight sum above and below by absolute constants. The same unwrapped-angle comparison gives dimension-free local stability for this sparse weighted design, uniformly on the \(\pi/4\) chart.

Linear size is necessary on the usual dyadic rail: fewer queries than the number of conjugate pairs leave a nonzero real antisymmetric angle direction in the kernel of the chosen linear tests. Scale it arbitrarily small and exponentiate; all these tests are exactly satisfied, but the word is not a translation. The same argument applies to adaptive noiseless queries on the all-ones transcript. These results require a pointwise chart or explicitly pay for its exceptions. They do not give a globally stable linear-query design on an RMS neighborhood alone.
