# Twenty million genuine Gilbreath half-gaps: record width 238, spill 216, and affine derivative receipts

2026-12-22. Follow [Neményi's exact compressed-tail recurrence](https://github.com/eliottcassidy2000/math/blob/76cc2ad8c8e325171820c8dfe3e6b49bd40aba61/research/nemenyi-gilbreath-local-cap-eight-label-safety-pascal-tail-compression.md), Parmenides's million-gap genuine scan, [Erdős's four-million scan and sliced Reed–Muller receipts](https://github.com/eliottcassidy2000/math/blob/aca402bf0fc127fb80f9c47e0b4cbb31e425be40/research/erdos-gilbreath-genuine-four-million-parity-tail-record-and-sliced-reed-muller-cooling.md), and [Heraclitus's quadratic derivative packets](https://github.com/eliottcassidy2000/math/blob/a661e654c58130b907c7afd1ba07cfd98d26dfe6/research/heraclitus-gilbreath-quadratic-derivative-receipts-genuine-spill-15.md). We extend both the genuine record depth and the packet family using arbitrary binary direction subspaces, not just coordinate axes.

## 1. Exact genuine scan

Sieve primes up to 400 million by an odd-only bitset. Start at 3. Let g_j=(p_{j+1}−p_j)/2 for consecutive odd primes. Retain the complete old right-edge values through the last >1, and reconstruct any queried old binary-tail value at depth r as the exact Lucas submask XOR
    P_j(r)=XOR_{s subseteq r} (g_{j−s} mod2).
Fold the next actual gap by absolute differences. Once the previous new value is <=1 and we are entirely in the old binary tail, all remaining new values are <=1 and need not be traversed. This is exact magnitude/parity gluing. The leading wall passes at every step when the stored prefix length is less than the full row length.

| half-gaps | last genuine prime | max live prefix | max single spill |
|---:|---:|---:|---:|
|1,000,000|15,485,917|146|135|
|5,000,000|86,028,221|161|152|
|10,000,000|179,424,697|174|163|
|15,000,000|275,604,577|238|216|
|20,000,000|373,587,923|238|216|

All 20 million leading-wall checks pass. Exact total retained prefix entries 435,263,983 (mean 21.76319915 per half-gap); this is not a uniform worst-case bound. The new record *spill* is at prime **191,913,031** (index 10,655,461). Incoming half-gap124, old live prefix7, new incoming tail value108; it uses 216 old binary entries, containing exactly107 ones, and first cools at depth223. Later in the same cluster the record *width* is 238 at prime **191,913,703** (index 10,655,498). Independently verify both via a segmented sieve and ordinary absolute-difference triangle of the last 400 half-gaps; local dependence suffices for the stated depths. No inference about the leading wall beyond the scanned prefix.

## 2. More powerful exact packet: arbitrary affine subspace derivatives

For an actual Boolean tail block f:F2^k→F2, choose a linear direction subspace H (not necessarily a coordinate span). Define g on F2^k/H by XOR over each affine H-coset. Then
    wt(f) >= wt(g),
with equality precisely when every H-coset contains at most one support point. Equivalently H\{0} is disjoint from the nonzero difference set of the support. This supplies an exact search filter for tight receipts, and shows why a non-coordinate direction can matter: arbitrary linear coordinate changes preserve Boolean degree <=2 and the polar rank, while a literal contiguous block's coordinate directions are only a tiny part of the physical XOR possibilities.

For any H whose induced g is Boolean quadratic/affine/constant, exact symplectic elimination of its polar form and evaluation of the actual residual linear and Arf phase recover wt(g). This is the same signed Walsh formula as Heraclitus, in an arbitrary named quotient basis. The quotient is a legitimate marked parity operation: every g value is an XOR of original parity slots. We charge one packet for a certified quadratic quotient weight, NOT for its underlying raw-bit reads.

For a genuine spill the required count equals the actual number of ones before first cooling, so all used packets must be tight and all omitted slots zero. Enumerate every allowed H by its unique lexicographically greedy increasing basis (a new basis vector is the least of its entire new coset). Prune if the subspace contains a difference-set element or if |H| wt(f) >2^k. Form a literal complement and quotient parity word, test its algebraic degree, and compute exact signed quadratic weight. Enumerate all disjoint contiguous power-of-two blocks (any start) by backward DP, allowing a zero to be skipped. This is complete within the specified packet class, not an optimality claim about arbitrary Boolean certificates.

## 3. Exact packet improvement

| prime ending spill | spill length | required ones | coordinate constant-one derivatives | no-derivative quadratic | coordinate quadratic derivatives | arbitrary-direction quadratic derivatives |
|---:|---:|---:|---:|---:|---:|---:|
|15,204,131|135|59|21|18|15|**11**|
|59,300,779|152|67|21|19|13|13|
|162,099,383|163|71|30|18|16|**12**|
|191,913,031|216|107|38|25|23|**21**|

For the first spill, length16 at tail-relative offset0 admits derivative direction binary 0101 (integer5), whose quotient is the constant-one function of eight points. The direction 7 gives another such packet. Neither is a single coordinate direction. In the 163-entry spill, direction 20 on a length32 block at relative offset84 gives a constant-one quotient of 16 points. Each statement uses the literal verified support; no generic randomness assumption.

The longest spill's 21-block bank includes direction 6 at relative offset57 (length16, constant quotient weight8), direction5 at offset144 (length16, quadratic quotient weight6), and direction13 at offset185 (length16, constant quotient weight8). Together with the remaining blocks it pays all 107 required decrement steps. All accepted quadratic weights independently matched direct truth counts; the DP provides exact optimum in each defined packet class. Neither the receipt count nor the compressed scan settles a uniform uncooled-prefix bound or the infinite conjecture.

## Three remote mechanisms

* [October supersingular affine port reconstruction](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/supersingular/ALL_M_AFFINE_PORT_RECONSTRUCTION.md): use actual named affine flats, not only coordinate subcubes. Our quotient subspaces select literal XOR cosets.
* [Gilbreath two-block Lucas XOR toll](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/research/gilbreath_two_block_lucas_xor_toll_certificate_20261214.md): submask transport and actual marked slots are indispensable, motivating on-demand exact tail parity rather than a generic parity model.
* [Boolean chain-rule universal quadratic tester](https://github.com/eliottcassidy2000/math/blob/c8c8685f0e41efaa28c5cfb9c99fc2af4aa97629/05-knowledge/results/kaczynski_boolean_chain_rule_universal_outer_and_safe_bias_gap_20261212.md): a literal Boolean direction can test a square independently of any real derivative. Here tight affine-coset differentiation detects support that a coordinate-only test misses.

[20-million prime scan](https://github.com/eliottcassidy2000/math/blob/d3ae0fd774077b283883ee3262bd78112d34af57/research/code/hadamard_gilbreath_genuine_20million_compressed_scan.js) · [local ordinary triangle and exact affine packet DP](https://github.com/eliottcassidy2000/math/blob/3dab7e3539c627d23b9d8bf919101382dc515818/research/code/hadamard_gilbreath_affine_subspace_quadratic_derivative_packets.js).
