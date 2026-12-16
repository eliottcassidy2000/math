# A faithful smooth Collatz realization can have globally bounded derivatives

The [ordered-ray obstruction and smooth half-plane realization](https://github.com/eliottcassidy2000/math/blob/863a78552b42c0887213140a3d3accc4fb2ad81a/research/collatz-exotic-smoothing-ordered-ray-forces-horseshoes-plane-faithful.md) leaves an analytic distinction. On the ordered ray with the marks at the usual integers, no interpolation can be Lipschitz: the distance between 2m and 2m+1 is one but the distance between their images m and 3m+2 is 2m+2. Does a smooth faithful extension still exist with a uniform differential bound? Yes, on a standard three-dimensional half-space after marking both the real logarithmic scale and the parity address. It neither proves boundedness of marked orbits nor settles Collatz.

## Logarithmic coordinate plus a parity gate

Let T be the shortcut Collatz map. For each n, let b_j(n) be the parity of T^j(n), and set
```
u_n = sum_{j≥0} 2 b_j(n) 3^(-j-1),    x_n = log n.
```
This is a real Cantor coding of the parity address from the [Bernstein–Lagarias system](https://www.cambridge.org/core/journals/canadian-journal-of-mathematics/article/3x-1-conjugacy-map/6975BB4A8C46CF6842217043AAF9EC13). The only identity needed is u_{T(n)}=3u_n−2b_0(n). Even marks have u_n≤1/3 and odd marks have u_n≥2/3. Their separation permits a smooth gate χ(u) that is zero on u≤1/3, one on u≥2/3, and has all positive-order derivatives bounded.

Choose a bounded smooth ℓ on the real line, with bounded positive-order derivatives, equal to log((3+e^(−x))/2) for x≥0. One may join this formula to a constant over a compact interval to the left of zero. Define
```
G(x,u) = (x − (1−χ(u))log 2 + χ(u)ℓ(x),   3u−2χ(u)).
```
Then G(x_n,u_n)=(x_{T(n)},u_{T(n)}). The first coordinate changes by a bounded amount, and the second differs from 3u by a bounded amount. Thus G is proper, smooth, globally Lipschitz, and has bounded derivatives of every positive order. The gate resolves the large even-to-odd image difference without imposing any monotonicity on the integer orbit.

## Remove accidental bounded dynamics

The mark set M={(x_n,u_n)} is closed and discrete because x_n tends to infinity. There is a nonnegative smooth η on R² with zero set exactly M and all derivatives bounded: cover R²−M by countably many compactly supported nonnegative smooth bumps whose positivity sets cover it, and weight bump j by a positive coefficient making its C^j norm at most 2^(−j). The finitely many earlier bumps have bounded norms in any fixed order, so the resulting series and every derivative converge uniformly in that order.

On R²×[0,∞) use the ordinary smooth map
```
F(x,u,y) = (G(x,u), y + y/(1+y) + η(x,u)).
```
It is proper, since bounded output bounds the G-input and bounds y. Its derivatives of every positive order are bounded. On M×{0} it is precisely the marked Collatz map. From any other point the vertical coordinate either starts positive or becomes positive in one step. Once it is ≥δ>0, every step increases it by at least δ/(1+δ). Every off-mark orbit therefore leaves every compact set. A marked orbit is bounded in this model exactly when its integer orbit is bounded, since the ternary mark is bounded and log n is proper on the positive integers.

This construction uses the same escape test as the half-plane model, but adds a uniform analytic bound through a smooth even/odd gate. A uniform bound alone is therefore insufficient to infer marked descent. A genuinely stronger, falsifiable target would be a faithful **nonexpansive** map in a proper metric: every orbit would then be bounded by its starting distance to the known two-cycle (compare with the corresponding alternating orbit). That would exclude divergence on the marked integers, but excluding additional marked cycles would still be necessary. The [flat reciprocal height criterion](https://github.com/eliottcassidy2000/math/blob/724457cb0a58175118f280e70b1638fff40e18fc/research/collatz-reciprocal-flat-certificate-and-topological-boundaries.md) asks for that remaining strict descent rather than merely a smooth or bounded-derivative carrier.

No smooth atlas or dynamical boundedness on the marks is asserted to follow from the coding itself.

## Sharp discrete metric endpoint: 1 is different from 1+ε

There is an unconditional proper metric on the marked integers making T λ-Lipschitz for **every** λ>1:
```
d_λ(m,n)=sup over k≥0 of λ^(−k) |log(T^k m)−log(T^k n)|.
```
Each log changes by at most log 2 per step, so the sequence under the supremum tends to zero. The k=0 term separates points and makes every bounded ball finite. Shifting the supremum proves the Lipschitz bound. In contrast, a proper metric making T nonexpansive exists **if and only if every integer orbit is bounded**. Necessity follows by comparing to the known two-cycle. For sufficiency use the same supremum with λ=1, which is finite under the bounded-orbit hypothesis and is still proper. This is a metric threshold on the countable mark set, not a claim of a smooth finite-dimensional nonexpansive extension. Thus even arbitrarily small Lipschitz excess alone cannot bridge the unresolved endpoint.
