# A single literal carry bit can see a packet outside both precision windows

The [guarded checkpoint code](https://github.com/eliottcassidy2000/math/blob/671166e82b08c48bc44c51c627f67b242e7ce01e/research/collatz-guarded-wheel-two-ended-checkpoint-code.md) has exact future/past visibility for capped dyadic and ternary residues of the table size. A new literal query has a different scope. If two candidate histories have **different actual table sizes** m<m′ at a checkpoint but agree in the two residue windows, one literal cell's **parity alone** distinguishes those two named candidates. If the exact sizes agree, no literal cell at that checkpoint can distinguish them. This is not a fixed-coordinate shortcut, nor a claim that every packet is visible in an arbitrarily small crop.

## A bit implementing any threshold in a band

For an odd table order m, write r_m(a,b) for its ordinary nonnegative entry. Since m is odd,
```
ab − r_m(a,b) (mod 2) = floor(ab/m) (mod 2).
```
Given two named candidates m<m′, use the common address (2,(m+1)/2) for m≥3. The even product m+1 wraps once at m and not at m′, so its actual residue parity differs. The table of order one has no nonzero shared address; this boundary case is not part of the rule.

More generally suppose the unknown order is known to be one of K named odd candidates in a band [L,U], L≥3 and U≤2L−2. A query can split them at **any** cut between consecutive candidates: choose an even t between them and use (2,t/2). For all candidates this is a valid shared address and t<2L, so its residue parity reports exactly which side of the threshold contains the unknown order. Adaptive binary search therefore uses ceil(log₂ K) parity replies, which is information-theoretically sharp. It also detects a hidden packet whenever its two possibilities give different exact orders with all other bits fixed. Without that promise it recovers only the order, not a packet history from an ambiguous endpoint.

Compare the [one-wrap exact residue](https://github.com/eliottcassidy2000/math/blob/768545ad0107156b7c4cd9d3b470c1c567d8fdd8/research/collatz-one-literal-wrap-reads-exact-table-size-in-band.md), which reads the whole order in one *integer* answer. The difference here is a one-bit reply whose coordinate is allowed to depend on previous replies. The operation uses the physical order as its unknown modulus, not a prescribed residue modulus.

## A sharp square crop, and a limitation on using only parity

For two distinct odd orders m<m′ with m≥3, the smallest square crop [0,B]² on which **exact** entries can differ is B=ceil(sqrt(m)). Below it every product is strictly less than m. At (B,B) the product is ≥m and less than lcm(m,m′), since the latter is an odd multiple of m at least 3m while B²<3m. Coincident residues would require the difference between product and common residue to be a positive multiple of that lcm, impossible. The address is valid in both tables.

For parity rather than exact entry, the same square-optimal rule works whenever B²<m′: the smaller table wraps once (B²<2m for odd m≥3), and the larger does not. If both wrap once their residue parities can agree despite different actual residues. Thus the balanced square gives the smallest crop for exact data; the unbalanced threshold address guarantees one parity bit even for very close orders.

In the [same-endpoint swapped-hop example](https://github.com/eliottcassidy2000/math/blob/4fbef2bb3ea116af005be14208259e85853608bc/research/collatz-swapped-hops-same-endpoint-first-literal-witness.md), the middle orders 45 and 2901 already disagree in the single parity bit at (7,7), but no endpoint cell ever separates the equal terminal tables. This is a literal-read result, not an escape certificate.
