# The long-overlap mixture limit has a logarithmic finite-width correction

Continue [Gauss's exact limit](https://github.com/eliottcassidy2000/math/blob/0754893e23d53681a29f55e17d5f63e46359f235/research/gauss-gilbreath-long-overlap-exact-geometric-limit.md). Fix an alphabet size A≥2 and q=e^(−τ/L), where L is the number of shared blocks and τ ranges in a compact positive interval. For **every** marked entrance, the best discounted mixture of paths has TV distance from the uniform edge law given by

    1−e^−τ − τ e^−τ (log_A L)/L + O(1/L),

uniformly over the entrance. The logarithmic correction is the same as for a mixture that simply appends independent uniform blocks; such a mixture is thus optimal up to O(1/L), not necessarily exactly optimal.

## Match the reachable-cylinder lower bound

The edges at time j before L retain L−j fixed blocks in front. For a given j their support has uniform mass A^(−(L−j)). For j from zero to L−R, the union has mass at most A^−R/(1−1/A) regardless of how the fixed prefixes overlap. That union carries geometric mass at least 1−q^(L−R+1). Use R=ceil(log_A L): the lost mass is O(1/L), while

    1−q^(L−R+1) = 1−e^−τ − τ e^−τ (log_A L)/L + O(1/L).

This proves the lower bound at the desired precision.

## Uniform appends fill the same late mass

When appending independently and uniformly, the edge law at j<L is uniform on its cylinder, with pointwise density at most A^(L−j) relative to uniform. At j≥L its density is one. Choose an integer K depending only on A and the compact τ interval, and let R=floor(log_A L)−K. Retain just times j≥L−R in the discounted law. Their pointwise density is at most

    q^L + (1−q) Σ_(i=1..R) q^(L−i) A^i
    ≤ q^L + (τ/L) A^(R+1)/(A−1).

Choose K large enough so the displayed upper bound is at most one throughout the parameter interval: q^L=e^−τ, and the second term is at most τ A^(1−K)/(A−1). The retained tail is therefore a submeasure of the uniform target, of mass exactly q^(L−R). So the whole mixture's TV is at most 1−q^(L−R), giving the same expansion. The argument does not need cylinders to be nested, and it does not claim a corresponding upper bound for a single tape or for actual primes.

The scale uses the directed count of how many marked blocks remain, not the undirected graph distance. Recovering a stationary reference law at growing width requires keeping even the final logarithmic number of unreplaced blocks in view.
