# The Syracuse guard height has a full moment spectrum

Use the [dense delay height perpetuity](https://github.com/eliottcassidy2000/math/commit/355e48563ed52bc4115cc6907567b4de1a39e00e) and the [minimum-address decoder](https://github.com/eliottcassidy2000/math/commit/64e2bd1fa8e51511bfcbc2af99ddc4e8f96ec0b3). For d/k->alpha in (0,log_2(3/2)), let beta>0 solve

    (2/3)^beta / [1−alpha(2^beta−1)] = 1,

before the denominator's pole. This root exists uniquely by strict log convexity, negative derivative of the log at zero, and divergence at the pole.

**Uniform spectrum.** Every positive p<beta gives bounded E H_k^p, and these moments converge to the corresponding perpetuity moments. For p>=beta the moments diverge as k grows. In particular the first-moment boundary at alpha=1/3 is just the p=1 cross-section: for any p>0 its density boundary is (1−(2/3)^p)/(2^p−1).

For a suffix of length l<=k, its occupancy N_l in a uniform weak composition has binomial factorial moments

    E binom(N_l,j) = (d falling j) (l rising j) / ((k rising j) j!).

These follow by stars and bars, or differentiating the marked suffix generating factor (1−zx)^(-l). Bounding the factorial ratio by (d/k)^j gives E z^N_l <= [1−(d/k)(z−1)]^(-l) for z>=1 before the pole. For l>k the same bound holds since N_l=d and the right side grows with l. Combine z=2^p with the inherited height series, whose l-th term is bounded by (2/3)^(l−1) 2^N_l. For p<=1 use subadditivity of the p-th power; for p>1 use the norm triangle inequality. Both sums converge uniformly whenever the root inequality is strict. Pick a slightly larger exponent still below beta to get uniform integrability and moment convergence. For the limiting perpetuity H=B+A H', with A=(2/3)2^K, B=2^K−1 and K geometric of mean alpha, a hypothetical finite p moment at or above beta contradicts E H^p > E (A H')^p >= E H^p; the strict gain comes from K>0. If A's p moment is infinite the same inequality already implies divergence. Convergence in distribution and truncation then force divergence of the finite-width moments.

**Exact logarithmic tail of the limiting height.** We have log Pr(H>x)/log x -> −beta. The moment bounds give the upper exponent. For the lower exponent tilt the iid increments Y=log(2/3)+K log 2 by exp(beta Y); their tilted law has positive finite mean v, since the root is on the increasing portion of the moment curve. After l=ceil((1+epsilon)log x/v) steps their sum is in [(1+epsilon/2)log x,(1+2epsilon)log x] with tilted probability tending to one. Undoing the tilt makes the event probability at least x^(−beta(1+2epsilon)+o(1)). The l-th summand in the infinite height series exceeds x on that event for large x: its leading term is a fixed constant times exp(sum Y), and the subtraction term is bounded. Send epsilon to zero.

Hence the minimum-address decoder's error is at most C_p 3^(−p g) at g extra digits, uniformly at large widths and every p<beta (fixed normalization factors are absorbed in C_p). The beta slope is sharp for the **height tail**, not necessarily for actual decoding error: a large address need not share its residue with a smaller admissible address. This distinction is why the separate entropy lower bound matters.
