# A reciprocal cosine grid removes one logarithm from exact GRH sampling

The [growing Riesz order](https://github.com/eliottcassidy2000/math/commit/585dfc4e36f455b58cb25b4a19bbddf57729cb9c) reduces the integer marks per logarithmic window to \(O(T(\log T)^2)\), where \(T=\log X\). A reciprocal-coordinate norming grid gives \(O(T\log T)\) integer abscissae, with a constant comparison factor on each block. It uses the same rational prime weights; the stable polynomial comparison is a proof device and need not be evaluated to perform the test.

Use the previous ramp \(W_r(u)=(1-u/2)_+^r-2(1-u)_+^r\) with \(r=\lceil T\rceil\), and the prime-only normalized stream \(F_r(t)\). The previous explicit formula and short-window annihilator apply uniformly for any polynomially growing order: coefficients have the same summable majorant and the coefficient of each fixed zero loses only \(r^{-\Re\rho}=e^{-o(T)}\). Use a window of half-width \(C\log T\) with the fixed \(C\) from the [short logarithmic window theorem](https://github.com/eliottcassidy2000/math/commit/5d6eb212b522e0ca7a4309598bc8336bbb57ac3c), or any wider window with \(\log T\ll L=o(T)\). The claimed number of sites is for the former.

## The reciprocal chart keeps normalization stable

Partition each dyadic shell into 64 equal blocks with integer endpoints at large heights. A block is \([X_0,X_1]\) with \(X_1/X_0\le1+1/64\). Put \(y=1/x\), \(J=[1/X_1,1/X_0]\), and retain the observable \(U_r(y)=x^{1/2}F_r(\log x)\), not \(x^{r+1/2}F_r\). A prime contributes
\[
              \chi(p)\log p\,[(1-py/2)_+^r-2(1-py)_+^r].
\]
Knots outside \(J\) give polynomials of degree at most \(r\) or zero throughout the block. For an interior knot, its activated linear factor before raising to the \(r\)-th power is at most
\(p|J|\) or \(p|J|/2\), respectively, and the relevant \(p\) is at most \(X_1\) or \(2X_1\); both bounds are at most \(1/64\). There are \(O(X_0)\) candidate primes even by counting integers, and their logarithms are \(O(\log X_0)\). Thus \(U_r=P_r+E_r\) with a polynomial of degree at most \(r\) and
\[
  \|E_r\|_{\infty,J}\ll X_0\log X_0\,64^{-r}.
\]
After the \(x^{-1/2}\) normalization this is exponentially small throughout the window. Most importantly, \(x^{1/2}\) varies only by \(1+O(1/64)\) within the block: there is **no** varying \(x^r\) factor left to amplify the comparison.

## Stable integer nodes

In each \(J\), take the affine image of the cosine grid \(\cos(\pi j/(4r))\), \(0\le j\le4r\). Round each reciprocal \(x_j\) to an integer in the physical block (certified approximations within a small fixed absolute tolerance are sufficient). In the \(y\)-chart each displacement is \(O(X_0^{-2})\). These nodes remain distinct for large \(T\): their separation before rounding is \(\gg |J|/r^2\).

For a polynomial \(P\) of degree at most \(r\), \(P\) of the affinely scaled cosine is a trigonometric polynomial of degree at most \(r\). The classical trigonometric Bernstein inequality \(\|Q'\|_\infty\le r\|Q\|_\infty\) gives
\[
   \|P\|_{\infty,J}\le (1-\pi/8)^{-1}\max_j |P(y_j)|
\]
at the exact nodes by the nearest angular sample. This holds for complex polynomials by the same inequality, or by taking real parts after a unit phase. Markov's polynomial derivative bound on \(J\), \(\|P'\|_{\infty,J}\ll r^2|J|^{-1}\|P\|_{\infty,J}\), shows that rounding adds at most \(O(r^2/X_0)\|P\|_{\infty,J}\) to the comparison. This is absorbed into the left side. These are the standard stable cosine grids of [polynomial approximation](https://people.maths.ox.ac.uk/trefethen/8all.pdf#page=8); the oversampling avoids the need for an interpolation formula.

Apply this comparison to \(P_r=U_r-E_r\). The normalized block supremum is therefore at most a fixed constant times the largest normalized integer-node value plus an exponentially small error. An \(L^2\) lower bound over the window implies a supremum lower bound after dividing by a polynomial factor in the window length. The existing zero-side argument gives the positive exponential rate whenever a character has an off-line zero, and uniform \(O(1)\) under GRH. The new grid preserves those statements, with \(O(r)\) nodes per block, \(O(1)\) blocks per dyadic shell, and \(O(\log T)\) shells. The exact rational scores are the same rounded prime-product scores (or streaming integer moments); exact-conductor CRT contrasts can still be applied. No prime gap theorem, additional arithmetic cancellation, or reduction in the prime input range is used.
