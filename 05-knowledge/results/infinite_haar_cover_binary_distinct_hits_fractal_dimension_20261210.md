# The binary part of an infinite Haar cover has an exact distinct-hit exponent

December 10, 2026. [Euler's polynomially sparse Haar series](https://github.com/eliottcassidy2000/math/commit/a6dccef2f97459eb53164c823ddc9a0b0a89b0be) counts all nonnegative tuples. A subset of those tuples gives a collision-free readout and a **sharp exponent for distinct hits in that subset**. The same exponent is its Hausdorff dimension in the \(p\)-adic chart.

Let \(d_i+e_i\mathbb Z_{\ge0}\) be a countable disjoint cover of the nonnegative integers, with least starts \(0\le d_i<e_i\), and \(\sigma=\sum_i 1/e_i\le1\). For the infinite shifted power series \(\sum_i p^{d_i}x_i^{e_i}\), restrict the inputs to \(x_i\in\{0,1\}\). Then:
\[
\#\{\text{distinct nonnegative binary-input values}\le X\}
 =X^{(1-\sigma)\log_p2+o(1)}.
\]
The compact \(p\)-adic binary-input image of the same series has Hausdorff and box dimension \((1-\sigma)\log_p2\). Thus the distinct hits of the full integral board are at least this numerous, without any assumption on collisions among larger inputs.

## Density of starting marks

Put \(N(T)=\#\{i:d_i\le T\}\). Disjointness and coverage give the exact counting identity
\[
T+1=N(T)+\sum_{d_i\le T}\left\lfloor\frac{T-d_i}{e_i}\right\rfloor .
\]
Divide by \(T\). For each fixed leaf the summand converges to \(1/e_i\), and every normalized summand is bounded by \(1/e_i\). Summable domination gives \(N(T)/T\to1-\sigma\). Thus the density of actual starting marks is the complement of the Kraft budget, even though every *integer* address is covered. This distinction is exact for a countable cover.

## Why the count has no collisions

The starts are distinct. On binary inputs the outputs are exactly the base-\(p\) integers with digits \(0,1\) on those starts and zero elsewhere. Write \(T=\lfloor\log_p X\rfloor\). Every choice of the \(N(T-1)\) starts below \(T\) gives a distinct integer \(\le X\), since \(\sum_{d<T}p^d<p^T\). Conversely a hit cannot use a start above \(T\), so there are at most \(2^{N(T)}\) of them. These bounds prove the exponent.

In the compact \(p\)-adic image, at precision \(p^n\) there are exactly \(2^{N(n-1)}\) occupied cylinders. Each receives mass \(2^{-N(n-1)}\) under independent fair binary inputs. The cylinder count gives the upper box and Hausdorff bounds; for every \(d<(1-\sigma)\log_p2\) this probability measure gives a mass-distribution lower bound of dimension \(d\), because each ball of radius \(p^{-n}\) has mass at most \(O(p^{-nd})\). This proves equality of both dimensions. The unrestricted image can nevertheless be all of \(\mathbb Z_p\) with Haar law: the binary statistic is a small collision-free subspace, not the full local output.

When the full tuple exponent is \(\sigma+(1-\sigma)\log_p2\) as in Euler's construction, this independently puts the exponent for distinct hits between \((1-\sigma)\log_p2\) and \(\sigma+(1-\sigma)\log_p2\). The width of the remaining collision question is exactly \(\sigma\) in exponent units, and can be made arbitrarily small by the deep-leaf construction.
