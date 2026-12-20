# The sharp many-label coefficient forces asymptotic interval shape

The [distance-band metric law](https://github.com/eliottcassidy2000/math/commit/2d5494949babaf83a1bfa0c125bf4413d011e4f9) and [Euler’s arbitrary-label lower bound](https://github.com/eliottcassidy2000/math/commit/29633edd7f009cb369ba14d36719e02b08bed10b) give the same leading constant for consecutive, disconnected, and randomized names. Equality at that scale is rigid: after an aggregate \(o(1)\) amount of metric mass is discarded, every leading-order optimal bank is close to intervals in the precise senses below.

Use the same \(A(v)\), and put \(S=\int_0^\infty A(v)^{1/3}dv\), \(\Phi(v)=S^{-1}\int_0^v A(w)^{1/3}dw\). The coordinate \(y=\Phi(v)\) ranges over \((0,1)\). Suppose a sequence of \(M\)-name banks, possibly randomized, has coefficient loss \((1+o(1))S^3/(12M^2)\). Write \(g_i(y)=f_i(\Phi^{-1}(y))\), where \(0\le f_i\le1,\ \sum f_i\le1\). There are intervals \(I_i\) (possibly empty and initially allowed to extend past \([0,1]\)) such that
\[
 \sum_{i=1}^M\|g_i-\mathbf1_{I_i}\|_{L^1(\mathbb R)}=o(1),\qquad
 \frac1M\sum_{i=1}^M(M|I_i|-1)^2=o(1).
\]
Extend \(g_i\) by zero outside \([0,1]\). The interval centers, with arbitrary centers in \([0,1]\) for empty intervals, have empirical distribution converging to uniform. In particular the ordered centers differ uniformly by \(o(1)\) from the ordered uniform grid. This is a mass-weighted rigidity statement; it does not say all individual label cells are intervals at finite \(M\), or that every cell has uniform relative error.

## Trim negligible mass at a cost that cannot increase the loss

Recall \(R_v(t)=R(vt), b_v=\int R_v\,d\mu, P_v=R_v/b_v\). Loss of a cell \(f\) is exactly \(2\int f b_v D(P_v\|\bar P_f)\,dv\). Splitting a cell only decreases the sum charged by the original pooling, by subadditivity of the homogeneous convex functional. On a compact distance interval the curve \(v\mapsto P_v\) is bi-Lipschitz into \(L^2(\mu)\): strict injectivity follows by evaluation at \(t=0\) and then monotonicity of \(R\), and its derivative has uniformly positive norm. Bounded-density entropy therefore controls the ordinary within-cell second moment on that compact interval.

Restrict all cells to \([a,H]\) with \(0<a<H<\infty\), then trim points farther than \(\delta\) from each restricted cell’s ordinary mean. Unused mass on the interval is \(O_{a,H}(M^{-2})\) because \(J(R_v)\) has a positive compact minimum there. Total trimmed mass is \(O_{a,H}(M^{-2}/\delta^2)\) by the second-moment bound. For fixed \(a,H,\delta\), the local Taylor lower bound of the arbitrary-label proof applies to all trimmed cells. Using the pairwise-variance identity, freezing \(A\) and \(\Phi'\) on each small cell translates it into
\[
 D_M\ \ge\ (1-O_{a,H}(\delta)) S^3
       \sum_i\int g_i^\#(y)(y-\bar y_i)^2\,dy .
\]
Here \(D_M\) is the full coefficient loss, \(g_i^\#\) is the trimmed cell in the \(y\) coordinate, and \(\bar y_i\) is its trimmed mean. For the metric conversion, the pairwise formula in ordinary \(v\)-mass gains two factors of \(\Phi'\) from the coordinate difference and one from the mass conversion, giving exactly \((\Phi')^3=A/S^3\). By taking \(a\downarrow0,H\uparrow\infty,\delta\downarrow0\) slowly along the given sequence, the inequality holds with a \(1-o(1)\) prefactor and the total retained \(y\)-mass tends to one. This uses only compact estimates: take a sequence of fixed compact intervals exhausting \((0,\infty)\), choose \(\delta\) for each compact to make the relative error small, then increase \(M\) enough that trimming and omission are negligible. The original \(y\)-mass is at most one, so the deleted \(y\)-mass is also \(o(1)\).

## The sharp packing inequality has a stability remainder

For a trimmed density \(0\le g\le1\) of mass \(\lambda\) and mean \(c\), let \(I\) be the interval of length \(\lambda\) centered at \(c\) and let \(\eta=\int_{I^c}g\). The missing mass inside \(I\) is also \(\eta\). Then
\[
 \int g(y)(y-c)^2dy\ \ge\ \lambda^3/12+\lambda\eta^2/2 .
\]
To see the remainder, first fill the nearest available exterior positions and remove the farthest interior positions. In each of the two symmetric strips, the width is \(\eta/2\). With \(R=\lambda/2\), the extra second moment is at least
\(2\int_0^{\eta/2}[(R+z)^2-(R-z)^2]dz=\lambda\eta^2/2\).
The argument allows fractional densities and does not require the centered interval to remain within the coordinate domain.

Apply this to every \(g_i^\#\), writing \(\lambda_i,\eta_i\) for its masses. The preceding lower bound, asymptotic optimality, and \(\sum\lambda_i\to1\) imply
\[
 M^2\sum_i\lambda_i^3\to1,\qquad M^2\sum_i\lambda_i\eta_i^2\to0.
\]
Indeed Jensen already forces \(M^2\sum\lambda_i^3\ge(\sum\lambda_i)^3\). The identity \(x^3-3x+2=(x-1)^2(x+2)\) gives the length conclusion. On cells with \(\lambda_i\ge 1/(2M)\), Cauchy–Schwarz gives \(\sum\eta_i=o(1)\) from the weighted remainder. The remaining cells represent \(o(1)\) mass by the length conclusion. Thus the aggregate \(L^1\) distance of the trimmed cells to their centered intervals is \(2\sum\eta_i=o(1)\). Restoring the deleted mass proves the asserted bound for the original bank.

Finally \(\sum_i|\lambda_i-1/M|=o(1)\) and all but \(o(M)\) centers are in intervals of length \(O(1/M)\). For a continuous test of the center, weighting centers by \(\lambda_i\) agrees to \(o(1)\) with integrating the test over the intervals, which cover \([0,1]\) up to \(o(1)\) aggregate mass error. Removing those weights changes the result by \(o(1)\). Uniformity of the limiting continuous distribution gives uniform convergence of the ordered center locations to their ranks divided by \(M\).

This adds a packing stability requirement to the [marked Gram carry comparison](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034): the right scalar coefficient forces a shape in the named metric. The [first-hit register](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42) motivates retaining and auditing a small exceptional mass separately; the [wired tensor overlap proof](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73) suggests using a single metric coordinate before claiming equal allocations. This is an iterated edge-readout theorem for the limiting pulse model.
