# A divisor bound for distinct positive power-sum hits

December 10, 2026. The [binary count on infinite Haar covers](infinite_haar_cover_binary_distinct_hits_fractal_dimension_20261210.md) gives a collision-free sector. A different, elementary argument handles power leaves whose real-volume exponents are sufficiently separated: it controls collisions without needing injective digit addresses or positivity of Fourier coefficients.

Let \(Q(x)=\sum_{i=1}^r c_i x_i^{e_i}\) with fixed positive integral \(c_i\), \(e_i\ge2\), and nonnegative integral inputs. Put \(\beta_i=1/e_i,\ \sigma=\sum_i\beta_i\), and order the slots as desired. Set \(\Delta=\max(0,\max_i(\sum_{j>i}\beta_j-\beta_i))\). Then the number of distinct positive hits up to \(X\) satisfies
\[
X^{\sigma-\Delta-o(1)}\ll \#\{1\le n\le X:Q(x)=n\}\ll X^\sigma
\]
in exponent notation. In particular, if each slot exponent \(\beta_i\) is at least the sum of later exponents, the exact exponent of distinct hits is \(\sigma\). This condition always holds for a two-slot form after putting the smaller power degree first, even if the two degrees differ.

## First differing slot

Choose an inscribed rectangular box with \(H_i\asymp X^{\beta_i}\) choices per slot, all sums at most \(X\). For example make each summand at most \(X/r\). If two tuples give the same sum, either they are equal or there is a first differing slot \(i\). The previous slots have \(\prod_{j<i}H_j\) common choices. The later slots have at most \(\prod_{j>i}H_j^2\) ordered pairs of choices, fixing a nonzero difference to be accounted for at \(i\).

For a fixed nonzero difference \(n\), the equation \(c(u^e-v^e)=n\), \(u,v\ge0\), has at most \(\tau(|n|)\) ordered pairs. If \(c\nmid n\) it has none. Otherwise the sign fixes the order, and the positive difference \(|u-v|\) divides \(|n/c|\); for each such gap \(h\) the function \((v+h)^e-v^e\) increases strictly with \(v\). The divisor bound \(\tau(n)=n^{o(1)}\) makes this \(X^{o(1)}\) uniformly for the differences used here. Dividing the first-difference counts by the tuple count \(\prod H_i\) gives at most \(X^{\Delta+o(1)}\), including the diagonal. Cauchy–Schwarz between representation multiplicities and distinct hits now gives the lower exponent. The outer rectangular box gives the upper exponent.

## Shifted cubes in each fixed ternary chart

In \(x^3+3y^3+9z^3\), keep at most two nonzero variables. In the integers the resulting distinct hits have exponent exactly \(2/3\), even **within each fixed residue class modulo \(3^k\)**. For the lower bound, the [minimum-support local constructor](shifted_power_haar_exact_sparse_digit_constructor_20261210.md) provides a two-variable solution for that residue class. Pick its pair of slots (if there is only one, allow a second with residue zero), then restrict their two nonnegative input boxes to the appropriate fixed residue classes. Their sizes still have exponent \(1/3\), and the first-difference argument is unchanged by restricting to progressions. The upper bound comes from the three two-slot rectangular boxes. Thus the same sparse cover that solves every 3-adic target with two active variables gives a globally zero-density set of exact exponent \(2/3\) in every fixed 3-adic chart.

For an infinite Haar board, any fixed dominant finite prefix gives this lower bound with its own exponent sum. Later leaves can be set to zero. This is independent of the binary-sector lower bound and does not settle the full collision count for infinite boards.
