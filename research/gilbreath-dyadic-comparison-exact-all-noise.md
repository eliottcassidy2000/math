# Sharp fixed Gilbreath comparison banks for errors and erasures

Extend the [one-error dyadic prism](https://github.com/eliottcassidy2000/math/blob/6bb71ab5f419f67f16418031c312e53f8f522fba/research/gilbreath-dyadic-comparison-prism-one-error.md). Let N=2^m, and ask for recovery of an arbitrary mod-4 sign tape, up to its global flip, using only actual nonwrapping dyadic-depth comparison cells. Allow e wrong bits and u known erasures among the reads, and let k=2e+u+1. If reads are repeated, each response counts separately and has its own error/erasure status. The tape is not assumed random.

**Exact fixed budget:**
- N=1: zero.
- N=2: k.
- N=4: 2k for even k and 2k+1 for odd k.
- N≥8: N−1 for k=1, and kN/2 for every k≥2 (including k>m if repeats are allowed).

For the cube-registered cells, no repetitions are needed exactly when k≤m (apart from the vacuous N=1 case).

## Cut code and proof

On odd primes p_i set x_i=(p_i−1)/2 mod 2. The half-gap difference row at depth 2^j−1 has parity x_i+x_(i+2^j), because taking absolute differences reduces to 1+S over F2, whose 2^j-th power is 1+S^(2^j). Taking precisely the starts with bit j zero gives the edges of Q_m. No wraparound cell enters the constructions.

Read multiplicities are edge multiplicities. For two inputs differing on a set U, the read words differ on precisely the cut delta(U); the minimum nontrivial cut must therefore have size k. Necessity follows by erasing up to u differing positions and splitting the remaining at most 2e between the two inputs. Sufficiency follows from the same distance inequality. Single-vertex cuts force at least kN/2 reads; k=1 instead needs a connected graph and hence N−1. The statements are about a fixed bank, not the adaptive cycle-space-edge problem.

For each 2≤d≤m, start with a cyclic Gray ordering on Q_(m−d+2). Its Hamilton cycle is 2-regular and 2-edge-connected. Multiply by Q_(d−2), using separate cube factors, to get a spanning d-regular graph with minimum cut d. Inductively in a prism over a j-regular, j-edge-connected graph: if both layers split, the cut has at least 2j edges; if one splits, it has at least j internal and one matching edge; if neither splits, the matching has all |V|≥j+1 edges. Each product therefore adds one to the optimal distance and retains the incidence lower bound with equality.

Superimposing fixed banks adds their guaranteed minimum cut, even when cells overlap (which then get read repeatedly). If m≥3 and k>m, write k=qm+r. For r=0 or r≥2 use q copies of Q_m plus the degree-r bank when needed. For r=1, split the leftover m+1 into (m−1)+2 and use q−1 copies of Q_m plus those two banks. This proves the formula for all k. A no-repeat cube bank has degree at most m at every vertex, which proves the distinct-cell cutoff in that convention.

## The four-site exception

For N=4, the registered graph is C4. In a weighted four-cycle, every two distinct edges form a cut, so each pair of weights must sum to at least k. The bound 2k is attained with all weights k/2 for even k. For odd k an exact sum 2k would force every pair to sum to k by considering complementary pairs, impossible in integers. The weights floor(k/2), ceil(k/2), ceil(k/2), ceil(k/2) instead give 2k+1. Even if the extra unregistered length-one comparison (site 1 to site 2, indices from zero) is allowed, equality at 2k would force each degree to be k. The nonadjacent sites 0 and 3 would consume all 2k reads, so that extra comparison cannot appear. Thus **one lie on four sites needs seven reads, not six**. Doubling a matching gives weights 2,1,2,1 and leaves a two-edge cut of weight 2.

## Decoder and limits

Fix an anchor. For any other site, find k edge-disjoint paths to the anchor by a unit-capacity flow (parallel read copies count separately). XOR the reports on each path, discarding paths containing an erasure. At most u paths disappear and at most e remaining path parities are wrong, so a strict majority recovers the site's anchored sign. This is a direct polynomial-time decoder, without enumerating error masks. If all low j coordinates are forbidden, apply the result to each surviving cube component; the ambiguity is one complement per residue class. The cut bound does not prove that actual prime signs ever supply a requested mismatch or that a parity read recovers an integer half-gap.
