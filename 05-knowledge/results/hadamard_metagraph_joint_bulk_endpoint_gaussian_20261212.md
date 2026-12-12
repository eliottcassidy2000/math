# Two independent scales for a random marked metagraph line

For a fair path tiling and its chord complement, put Y=H/(n!/2^(n−1)) and C=(Y+Y')/2. The joint limit is

    (√n·(C−1), n^(3/2)·(Y−Y'))  →  (N(0,2), N(0,32)), independently.

This concerns the actual paired tiling law, with multiplicities. Separate marginal Gaussian laws do not imply the assertion; the separation below uses independent physical chords. It is not a lattice local limit or a universal target selector.

## The bulk quadratic law, by cumulants

Let W be the signed wedge sum in an ordinary uniform tournament, so the leading normalized Hamilton term is 2W/(n)_2. Its variance is exactly n·binom(n−1,2), since different unordered wedges are different products of independent signs.

For a fixed r≥3, each joint cumulant of r wedge monomials is zero unless the dependency graph (joining monomials sharing an edge variable) is connected and every edge appears an even number of times. The first is independence of cumulants; the second follows also from the partition formula, because a product of block expectations must have every edge even in every block. A connected surviving union has at most r edges and r+1 vertices. Thus the r-th cumulant is O_r(n^(r+1)), negligible after division by n^(3r/2). The normalized moments therefore converge to Gaussian moments (which determine the distribution). In particular √n·2W/(n)_2 converges to N(0,2). This proves the required marginal without assuming a quantitative Gaussian approximation.

## Why the two reads separate jointly

Let W_int consist only of wedges all three of whose vertices are internal spine vertices and both of whose edges are chords. It depends **only** on internal chords. Compared with the unconditional W one can couple by holding these same independent chord bits and adding fair missing signs. The excluded wedge terms either touch a named endpoint or use a spine edge, hence number O(n²); they are orthogonal under the fair full orientation and have L² norm O(n). Consequently √n·2W_int/(n)_2 has the same N(0,2) limit.

Under the actual tiling law, compare again to W_int. Wedges using two fair chords but an endpoint give O(n²) distinct products. Wedges using one forced spine edge and one chord have at most four terms for each chord, hence L² norm O(n); wedges using two spine edges have O(n) total deterministic weight. This bounds the full difference by O(n) L². The chord-complement board has the same W_int because each wedge uses two chord signs. The degree ≥4 remainder in either Hamilton height is O(1/n) tiling L¹ by the size-bias estimate from [the exact line Walsh note](hadamard_metagraph_line_walsh_height_lock_20261212.md). After √n scaling this vanishes, so the center has the same leading bulk variable on both endpoints.

By [the sharp gap theorem](hadamard_metagraph_line_gap_gaussian_endpoint_law_20261212.md), the leading scaled signed gap is a function only of chords incident to one of the two spine endpoints, with an error tending to zero in L¹. Those chords are disjoint from the internal chord variables of W_int. The leading variables are therefore independent at every order, and the two remainders vanish jointly. This proves the limit.

This gives an asymptotically exact sense in which absolute center and relative repair lie on separate axes. The finite cut-and-charge parity coupling still applies wherever that marked-apex model is used: asymptotic independence of broad fluctuations alone gives no control of individual integer targets.
