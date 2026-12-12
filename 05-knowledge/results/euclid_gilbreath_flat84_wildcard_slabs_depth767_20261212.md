# Wildcard gap transfers lower the flat-row-84 horizon to depth 767

The [cap-aware 73-wheel search](euclid_gilbreath_flat84_gap_bits_depth797_20261212.md) can jump across a block of currently unassigned parity slots in one exact transfer. The improved search rejects **770 selected sites**, lowering this residue-model branch to depth **767**. There is no claim of a survivor at 767, nor a claim about actual consecutive primes.

## An unconstrained block is an interval

Let $F(i)$ be the farthest available wheel-site index within the cap after site $i$. For $L$ consecutive wildcard selection slots, the exact set of reachable end indices from $i$ is
$$[i+L,\; F^L(i)]\cap\mathbb Z.$$
Indeed the lower endpoint is necessary because indices strictly increase, and the upper endpoint is the usual farthest-greedy bound by monotonicity of $F$. For any index in between, use farthest-greedy hops stopped at the desired endpoint; it arrives in at most $L$ hops. Insert unused intervening sites until the count is exactly $L$, which only shortens the hops. The statement also handles an empty interval. Binary lifting computes $F^L(i)$, and one cached mask per possible starting skip count implements a whole wildcard block. Known parity slots still use the exact single-step gap masks.

## Reductions and exact counts

The raw component can be represented by its gap word up to reflection. At fixed gap word its mod-four parity sequence differs only by a global complement; reversal preserves cap, periodicity, and the palindromic binary $\Delta^{85}$ filter. Therefore one representative per unoriented word is sufficient for an exclusion. On each representative I run the physical-gap check already at prefixes of 12, 16, 20 and 24, then continue the longer recurrence search on states that survive. In contrast to the 800-site exclusion, some short free prefixes now survive; the full run is needed for the reported claim.

| Selected sites | Raw components | Representatives | Coded candidates | Nodes | Gap checks | Gap rejects | Survivors or stalled |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 790 | 57226 | 28613 | 4986 | 10750056 | 2920771 | 2902786 | 0 |
| 780 | 91402 | 45701 | 9290 | 20513030 | 5332253 | 5280989 | 0 |
| 770 | 149148 | 74574 | 15949 | 66529943 | 21370418 | 20838443 | 0 |

The raw component maximum is 896 sites in all three runs. An independent small control checked 89,766 interval transfers against literal endpoint sets. The slab implementation also reproduces all counts in the 810-site 24-prefix pass before deduplication and early-prune changes. At 790 a prefix-only check has one surviving representative, but it is not a certified 790-site tape.

Compile the [replay source](euclid_gilbreath_flat84_wildcard_slabs_20261212.cpp) with `g++ -O3 -std=c++20 euclid_gilbreath_flat84_wildcard_slabs_20261212.cpp -o wheel-slabs` and run `./wheel-slabs 770 -24`; arguments 780 and 790 replay the other rows. The candidate phase still represents a single contiguous run of selected ranks; no step is allowed to reuse a wheel site.
