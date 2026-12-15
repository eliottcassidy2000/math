# One-switch Fermat rail: exact interval transport and its first failure

Take the [common-center square bank](https://github.com/eliottcassidy2000/math/blob/18ff66a316a36fcf26ebcbe31c7ebbf18ff4f3ff/research/heraclitus_mixed_rail_all_orderings_square_density_20261215.md), where A=9/4 and B=3/4 and the full rectangle of site marks is asymptotically independent at each good prime. Compare the earlier [twin sandwich and tensor rails](https://github.com/eliottcassidy2000/math/blob/f7d384ddde913a1031949d509e58aeca5764f9be/research/fermat-central-wall-sixtythree-and-twin-tensor-rails.md). A site mark still means the square read in that particular chart, not that its pair of flanks is prime.

## What to keep when there is one B

For a copies of A and one B, order i means A^i B A^(a−i), with i from 0 to a. Write l for the index of the first failed site along the lower row (a+1 if none), and u for the index of the last failed site along the upper row (−1 if none). Then the complete order register is the interval

    [u+1,l−1] intersect [0,a].

Indeed order i uses exactly the lower prefix through i and the upper suffix beginning at i. The result applies to arbitrary site masks, including actual integer squares, local square tests, and any additional sitewise guard. A common order across charts exists exactly when the largest lower endpoint does not exceed the smallest upper endpoint. In particular pairwise shared orders suffice; independent local existence does not. The gluing retains two ordered endpoints instead of the full mask or independently chosen words.

For independent Bernoulli(q) site marks, the exact probability of nonempty interval [L,U] is

    q^(a+2+U−L) (1−q)^([L>0]+[U<a]).

The positive marks are the lower prefix through U and upper suffix from L; the two optional negative guards are the next sites beyond those runs. The total success probability is q^(a+2)[1+a(1−q)]: order 0 contributes q^(a+2), and each later order contributes q^(a+2)(1−q) when it is the first successful one. At one good prime the site law from the source lets q=1/2 up to an O_a(p^−1/2) error. This gives (a+2)/2^(a+3), including 1/8 for two A's. At m independent good prime charts the shared-site law has q=2^−m. The ideal CRT joint-order proportion is therefore 2^(−m(a+2))[1+a(1−2^−m)], whereas allowing each prime its own order gives 2^(−m(a+2))(1+a/2)^m. For the actual square bank these are main terms modulo the product of the fixed primes, with additive error O_a(sum p^−1/2) from the site laws. These statements are not integer-square existence results. Exact enumeration through a=8 checks all interval histograms.

## Two B's: the first three-chart obstruction

In a 2-by-2 rectangle every order visits exactly one middle antidiagonal site, (2,0), (1,1), or (0,2). Use three charts, each rejecting a different one of these sites and passing all other sites. Every pair has a common path through the third site. All three have none. For the square bank, the source's full finite-field pattern counts give actual local residues realizing these three masks at any three sufficiently large distinct good primes; CRT makes them simultaneous at one integral parameter. This is a genuine obstruction to a single order across those charts, not just an artificial truth table. It does not assert an actual integer-square rail.

More generally, on a fixed grid the exact Helly number of feasible-order families (arbitrary site guards) is the maximum cardinality of an inclusion-minimal set of sites meeting every monotone path. For any globally incompatible family, choose such a minimal cut inside the union of the rejected sites, then one chart killing each site of that cut. Conversely one chart per site of a maximal-cardinality minimal cut has no common order, while deleting any chart restores one. This is the cut formulation of the local-to-global loss: thin rails reduce the relevant obstructions to pairs, but wider rails retain a multi-chart cut, not just a CRT sign or the common matrix endpoint.
