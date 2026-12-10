# Distinct-hit packing and uniform congruence sparsity in thin Haar forests
December 10, 2026. The [thin Haar forest](https://github.com/eliottcassidy2000/math/commit/a6dccef2f97459eb53164c823ddc9a0b0a89b0be) gives the exact exponent for **tuples**, while its binary tail alone gives a lower exponent for distinct integers. The following raises the distinct-hit bound and separately makes the sparsity uniform along divisible target classes.

Let \(F=\sum_i p^{b_i}x_i^{e_i}\), with distinct nonnegative \(b_i\), \(e_i\ge2\), disjoint native progressions \(b_i+e_i\mathbb Z_{\ge0}\) partitioning the nonnegative valuations, and \(\sigma=\sum_i1/e_i<1\). Write \(\beta=\log_p2\) and \(P=\prod_i(1-1/e_i)\). For \(\mathcal H(X)\) the distinct nonnegative values at most \(X\), one has
\[
 \boxed{\liminf_{X\to\infty}\frac{\log|\mathcal H(X)|}{\log X}
       \ \ge\ 1-P+P(1-\sigma)\beta .}
\]
This exceeds the binary-only exponent \((1-\sigma)\beta\). The tuple upper exponent remains \(\sigma+(1-\sigma)\beta\), not claimed to be attained by distinct hits. When \(\sigma\) is small the width of these two bounds is \(\sigma\beta+O(\sigma^2)\), since \(P=1-\sigma+O(\sigma^2)\).

## Pack each earlier power at a separate no-collision scale

Use the first \(J\) leaves at archimedean scales \(H_0=X,H_1,\ldots,H_J\). For leaf \(i\), choose integers \(x_i\) so that \(p^{b_i}x_i^{e_i}\in[H_{i-1}/4,H_{i-1}/2]\). There are \(\gg H_{i-1}^{1/e_i}\) choices, and adjacent such values are at least a constant times \(H_{i-1}^{1-1/e_i}\) apart, by the difference of powers. Put \(H_i=c_i H_{i-1}^{1-1/e_i}\) with a fixed small \(c_i>0\) so that the gap exceeds \(H_i\). For sufficiently large \(X\), also \(H_i\le H_{i-1}/2\).

At the last scale, independently select digits 0 or 1 on all remaining leaves with \(p^{b_i}\le (p-1)H_J/(2p)\). Their total is at most \(H_J\) by the geometric series, and different choices give distinct base-\(p\) integers. Recursing backwards, all components after the \(i\)-th leaf have total in \([0,H_i]\). Thus the first earlier leaf at which two choices differ separates the integers, regardless of the later choices; if none differs, the binary tail separates them. This is an injective construction, not a bound on collisions averaged over the original form.

Write \(P_J=\prod_{i\le J}(1-1/e_i)\), so \(H_J\) has exponent \(P_J\) in \(X\). The earlier choices give exponent \(1-P_J\) by telescoping their powers. The [native cover count](https://github.com/eliottcassidy2000/math/commit/a6dccef2f97459eb53164c823ddc9a0b0a89b0be) says the leaf-start count through \(T\) is \((1-\sigma)T+o(T)\); hence the binary tail gives exponent \(P_J(1-\sigma)\beta\). Take \(J\to\infty\) after the lower exponent.

## A uniform divisible-class control

For any \(k\ge0\), a representation divisible by \(p^k\) must have every nonzero term divisible by \(p^k\), since their native valuations are disjoint. Absorb the necessary input powers of \(p\), divide the target by \(p^k\), and move each \(b_i\) to its first available native position at or beyond \(k\), minus \(k\). These new nonnegative starts are still distinct. With \(Y=X/p^k\ge1\), the usual enclosing box gives a **uniform in \(k\)** count
\[
 \#\{n\in\mathcal H(X):p^k\mid n\}\ \ll_p Y^{\sigma+\beta}.
\]
Indeed only at most \(1+\log_pY\) shifted starts are active, and every floor-plus-one side costs at most twice its unrounded length. The assertion holds also for the tuple count. In particular when \(\sigma+\beta<1\), the relative density in the class \(0\bmod p^k\) tends to zero uniformly whenever \(X/p^k\to\infty\), even though every one of those classes passes the local congruence tests.
