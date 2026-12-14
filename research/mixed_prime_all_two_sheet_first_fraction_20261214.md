# Every two-prime sheet bank has the same first-fracture law

**Exact.** For distinct primes p<q, normalize by H=2pq. Through p+q the two-sheet spectrum is exactly the one-sheet overpartition spectrum, with orientations retained and no fractional levels. At p+q+1/2 there are exactly two oriented discrepancies (one up to sign). This removes q>2p+1 from [Kaczynski's separated-pair result](https://github.com/eliottcassidy2000/math/blob/dd550e1a240bd6adcc95c94b70977b881a98d327/research/mixed_prime_fresh_sheet_invariance_and_separated_first_fraction_20261214.md) and gives the integer census in the enlarged interval. The scope is two sheets, or extra sheets strictly larger than the tested budget by forced binary extension. This is an exact finite-transport spectrum theorem, not an Erdős-problem resolution.

## Quantize positive mass before counting support

Use the [bounded-core norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). In prime-free block b, the array A has zero row and column sums; A_ij is divisible by p^max(i−1,0)q^max(j−1,0). Its cost is b/4 times the sum of the larger of the two incoming-plus-outgoing absolute prefix budgets at every cell. Independent b-block costs add. Put K=p+q+1/2<2q.

No b≥2 block can use a q-exponent ≥2, by the cost bound bq. In b=1 no q-exponent ≥3 is possible, since q²>K. If column 2 is present, its positive mass equals its negative mass and both are positive multiples of q. Summing the q-direction alone gives its mass as a lower bound on cost: the second outgoing prefix is minus column 2. Since K<2q, the positive and negative masses are exactly q, not merely less than some real support bound. There are exactly two sites, +q and −q, and neither is divisible by p. Thus they are on rows 0,1. Orient column 2 as (q,−q,0,…).

Write first column A₀ and middle column −A₀−A₂. The q-direction cost is q plus the positive mass of A₀, an integer. Hence A₀ has positive mass at most p. It either stays in binary rows 0,1, or is (x,y,z) on rows 0,1,2 with z=±p, x+y=−z, and x,y of the same weak sign. Indeed a high row needs a multiple of p and all mass of its sign is thereby spent; exponent ≥3 would require p². The binary case costs exactly q+|x|, since along the binary p-direction the cell budget is just its own absolute weight.

For the high-row case, the increase over the q-direction budget p+q is (|x|+max(x,0))/2. To see this directly, the only potential excess cells are row 1 in columns 0 and 1. Before dividing by 4 their excesses are 2|x| and max(x+|x|,0). In column 1 the competing budgets there are q+x+p and q+|y| (use q>p). The other cells are row endpoints or belong to the binary column 2. Therefore cost p+q requires x=0, with both orientations of z permitted for fixed A₂; cost p+q+1/2 requires x=−1 and z=p. At the fractional level the array is exactly

    -1       1-q       q
    1-p      p+q-1    -q
     p       -p        0

or its negative. Every other nonzero block costs at least 1 and cannot accompany this half-step.

## Integer spectrum: join and split without changing cost

Compare to the bank {p} of the [one-direction signed-part theorem](https://github.com/eliottcassidy2000/math/blob/9c38a4531f38e025335ef02cdaf79b1b3edd2518/research/mixed_prime_collision_overpartition_bijection_20261214.md). With degree ≤p+q<2q, the only possibly occupied old block whose prime-free index is divisible by q is b=q. It is binary on p and has amplitude ±1 when occupied: an amplitude ≥2 costs ≥2q, and a high p-exponent costs ≥pq≥2q. Transport its normalized signed coefficient to column 2 as the signed q times the binary checkerboard. If absent, all arrays simply extend by the alternating binary q-factor.

If present, the remainder of the old budget is ≤p. In old b=1, the p-chain has outgoing prefixes u,v, with v divisible by p and |u|+|v|≤p. If v=0 the chain is binary. Otherwise u=0 and v=±p; these are precisely the adjacent high-row patterns (0,−z,z). Put this old b=1 chain in the new column 0, and use the forced column 1. All other old blocks extend by alternating binary q, with no cost change. The calculation above shows the new b=1 cost is exactly q plus the old b=1 cost, also when that old block is absent. The construction inverts by reading column 2 and column 0. Consequently the whole spectrum through p+q, including counts, consists exactly of the overpartition counts at integer levels. From p+q to the first fracture, any legal normalized cost is a half-integer: at each site both prefix budgets have the parity of its signed entry, and the sum of all signed entries is zero. At p+q+1/2 the single footprint above is attained and exhausts the oriented pair.

## Exact replay and archive transfers

An exact integer site-norm replay checked the boundary formula in 15680 cases: every pair p<q of primes ≤97, z=±p, x of sign opposite z or zero, |x|≤p. The proof itself does not use the replay.

- [Fibonacci rank rows and Zeckendorf](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/04-computation/fibonacci_additive_basis_farey_bridge_codex_s169.py): replacing one representation by a unique normal form inspired the join/split map. In this calculation the occupied q-part is the bit carried by the high slice; the smaller signed p-parts are recovered from its first column.
- [Fano/Golay flag octads](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/05-knowledge/results/chanpak_packets_octahedral_20261203/GOLAY.md): fixed octads cannot share a fixed point or a seven-cycle by parity. The transferred tactic is to quantize the permitted *mass* before reasoning about support. Zero-sum integrality is the invariant here, not binary self-duality.
- [Gilbreath metric sidecar](https://github.com/eliottcassidy2000/math/blob/eb2ef272f58769e56e46363ae4b3f1c4391fa0e0/05-knowledge/results/forest_20260926_gilbreath.md): a sign schedule does not determine metric gaps. Here the orientation and raw mass do not determine the physical cost: the two registered prefix budgets at one coordinate must still be compared.
