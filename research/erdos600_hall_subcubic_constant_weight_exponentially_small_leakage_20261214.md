# A constant-weight subcubic Hall system has exponentially small positive leakage

The [subcubic exact hardness](https://github.com/eliottcassidy2000/math/blob/bb0a6dd94bf04ccc67244a615cd1c3c66e02def2/research/erdos600_hall_strong_subcubic_outerplanar_20261214.md) and the [bounded-width additive scheme](https://github.com/eliottcassidy2000/math/blob/70423176e7d54e6daac6669231ab4521459b72ff/research/erdos600_hall_width_bounded_geometric_grid_additive_scheme_20261214.md) concern different precision regimes. Here is a simple obstruction to converting a column-normalized additive certificate to relative leakage: on a simple subcubic outerplanar graph with **no unary rows and coefficients only 1 and 2**, the optimum can be positive but exponentially small in the number of sites. The example has exactly computable optimum.

Take a triangle on \(x_0,u,v\) with rows \(|x_0+u|,|u+v|,|v+x_0|\). Attach a path of length L≥1 at \(x_0\) with rows \(|2x_{i-1}+x_i|\), \(1\le i\le L\). Let
$$Q= \min_{x\ne0} E(x)/\|x\|_1 .$$
Then \(Q=2/(2^{L+1}+1)\).

Indeed the square system of row forms is invertible: the odd triangle first forces its three values to vanish in the nullspace, and the path equations then propagate zero. For any invertible square row matrix A this minimum is \(1/\|A^{-1}\|_{1\to1}\); the inverse norm is the largest absolute column sum and is attained by a single row impulse in the output. For an impulse in any triangle row, all three triangle values have magnitude \(1/2\), and the path magnitudes are \(2^i/2\); the column sum is \((2^{L+1}+1)/2\). For an impulse in path row i, the entire upstream segment vanishes and the downstream magnitudes are \(1,2,\ldots,2^{L-i}\), giving column sum \(2^{L-i+1}-1\). The maximum is consequently the triangle-column sum, giving
$$ Q=2/(2^{L+1}+1). $$

This exponential scale uses no large coefficients or large cyclic core: one odd-cycle defect is transported down a read-only path. The example is a lower precision obstruction for turning one type of approximation into another, not a hardness theorem for relative approximation. In particular a fixed positive inside coefficient in the full Hall amplification can mask this small leakage. It does not resolve Erdős #600.
