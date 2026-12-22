# Even cycles of cube-port fragments: exact erasure law
Let the retained skeleton links form a vertex-disjoint cover by even cycles of length at least four, on m cube-minus-vertex fragments. Distinct links use distinct ports of their fragment. In the pair-probe game of [Kaczynski's even-spine theorem](https://github.com/eliottcassidy2000/math/blob/fcb9a40bc87a200e618805d58755c96783e434cf/research/gilbreath-even-cube-port-spine-exact-erasure-law.md), the exact guaranteed number of pairs is

    ceil((9m−e)/3), for 3m <= e <= 6m.

Lower bound: use the unbudgeted score 3s+z, where s and z count accepted and erased joint probes. On one cycle with n fragments, query a closing link first. Erasing it yields an unmarked even path, with score at least 9n−1, plus one. Accepting the link leaves an even path with both outward port sites deleted. The marked path guarantee is then 9n−3, and the accepted link adds three. Either way the cycle guarantees score 9n. Sum over cycles; at most e of the score can come from erasures. This strategy does not know how the global budget will be allocated.

Upper bound: partition the cycles into g=m/2 adjacent two-fragment blocks. Reserve one erasure for every one of the g links between blocks; use it if that link is queried. In every block assign five erasures, which bounds pair savings by four. The remaining e−6g erasures buy floor((e−6g)/3) further losses using the known eight- or eleven-erasure local adversaries (allow at most two further losses per block). These strategies survive arbitrary interleaving. The resulting cap is 4g−floor((e−6g)/3)=ceil((9m−e)/3), as required.

For the full prism replacement one can retain the two rim cycles, or a Hamilton cycle, and guarantee ceil(11m/6) pairs at e=7m/2. This improves the Hamilton-path guarantee by one when m is 4 modulo 6; it leaves the 56-site bracket 15–16 unchanged. This is exact for the retained graph only, without a prime realization or a claim on the full graph.
