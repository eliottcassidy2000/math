# Exact small-mass constant for the critical CRT Hausdorff gauge

Use the critical log-power gauge g, parameters α=4/3, β=k−1+α, d=2/β, and read φ(x)=c_k x^k+O(x^(k+1)) from the [critical gauge proof](https://github.com/eliottcassidy2000/math/blob/d907fc28e605c74c6e9d0713aa0d68477912c5de/research/erdos-gilbreath-critical-log-power-positive-finite.md). Keep cap C>0 fixed. For the full fixed-mass readout set F_s, with Hausdorff costs measured by **diameter**, there is an exact asymptotic as the total mass s tends to zero:

    H^g(F_s) / g(s^β)  →  (|k c_k| C)^d min_{0<a≤1} a^d / [1−(1−a)^3].

This is less than the naive whole-cylinder constant (|k c_k|C)^d. The uniquely optimal interval covers the top a fraction of the residual-coordinate band, in the direction toward u=C. Its lower endpoint fraction b=1−a satisfies 3b²=d(1+b+b²), with the unique root in (0,1).

## Local measure and geometry

Use the lower tree with 1/L≤u≤C−1/L, and the enlarged upper tree with 0<u≤C+1/L, where L=log(1/s) and s'=u s^α. Both have critical child-budget sum 1+O((log L)²/L), as the same quantitative bin estimate applies to either band. Equip either tree with the conditional probabilities proportional to g(s'^β). Uniformly over all nodes v in either tree rooted at s0,

    g(s_v^β) = (1+o(1)) μ(v) g(s0^β),       s0→0,

because the product of normalizers tends uniformly to one. Terminal finite branches can be put aside as a countable set for covering. In the upper tree, use all allowed positive residuals and regard its readout as a superset of the infinite original branches. It need not itself obey the original spacing rule.

At any sufficiently small node, its probability distribution across child residual coordinates converges uniformly in distribution functions to density 3u²/C³ on [0,C]. This follows from the u² gauge quotient and quantitative prime bin counts in the endpoint proof, including the negligible zone near zero. The child's entire readout, after subtracting the fixed prefix and φ(s) and dividing by s^β, lies at −k c_k u+o(1), uniformly over the band. Indeed φ(s−u s^α)−φ(s)=−k c_k u s^β+o(s^β), and the rest of the centered read is O(s^(αk))=o(s^β). Therefore the limiting probability in intervals of rescaled length z is at most P(min(z/A,1)), where A=|k c_k|C and P(a)=1−(1−a)^3. The best placement is at the high-u edge because the density increases there.

## Lower bound by all interval sizes

Let an interval I intersect multiple lower-tree addresses, and take their last common ancestor v. Write z=diam(I)/s_v^β. For z in any fixed compact subinterval of (0,∞), regular variation gives g(z s_v^β)/g(s_v^β)=z^d(1+o(1)) uniformly. The local probability estimate consequently bounds the interval mass divided by its gauge and multiplied by g(s0^β) by

    M+o(1),   M = A^(−d) max_{0<a≤1} P(a)/a^d.

This same bound extends to all z: when z is larger than a fixed number greater than A, bound by the whole node and use gauge monotonicity. For 0<z<ε the endpoint sibling estimate gives O(z^(1−d)) when z≥s_v^(η/2), and O(L_v z^(1−d)) otherwise, where η=2−α. The first bound tends uniformly to zero with ε, and the second does so with s0. Intervals with only one address have no mass. The mass distribution bound yields the desired limiting lower constant 1/M.

## Upper bound by grouping only high residuals

Fix a in (0,1). At each upper-tree node v, cover the children with u≥C(1−a) by one interval. Its diameter is at most (Aa+o(1))s_v^β, and their aggregate conditional probability is P(a)+o(1) uniformly for small s0. Therefore the interval costs at most
     
    ((Aa)^d/P(a)+o(1)) g(s0^β) · μ(group).

Start this selection at some arbitrary depth n. On paths not already covered, repeat it at each subsequent depth. First-hit groups are disjoint as tree events and their probabilities sum to at most one. The total probability of surviving m generations without a hit is at most (1−P(a)/2)^m, and the cost of covering those remaining nodes by their whole cylinders tends to zero by the uniform budget product and diameter bounds. All these coverings have maximal diameter tending to zero with n. Countably many terminal paths cost zero. This gives the limiting upper bound, and optimizing a matches the lower bound. Differentiating P(a)/a^d gives the stated quadratic for b.

The constant describes this auxiliary fixed-mass fiber, not the zero-score slice or prime adjacency.
