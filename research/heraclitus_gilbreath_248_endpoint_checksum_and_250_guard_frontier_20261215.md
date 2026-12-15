# One endpoint checksum at 248, and the optimal local return at 250

**Finite exact.** [Standalone joint replay](https://github.com/eliottcassidy2000/math/blob/4924944b62db514154aa0bb2bf8f2df24f2180e0/04-computation/heraclitus_gilbreath_248_checksum_250_profiles_20261215.cjs). All folds use the original units and prime row at depth zero.

## A sharp normalized checksum for the two bad endpoint fibers at 248

Use [Weil's two-anchor mod-56 chart with uniform 3/5 exclusions](https://github.com/eliottcassidy2000/math/blob/9c603590e57680eef0aa015554c3537077b2a9d9/research/weil_gilbreath_248_guard_from_raw_span_one_gap_bit.md). Write i,j for the changes in the two marked endpoint labels (offsets −1,0), divided by 56. They are integers, and the actual pair is (0,0). A lift is bad if it fails either the guard or any of the seven ceilings. Here is the whole pair census, rederived from the nondecreasing lift register:

| (i,j) | lifts | bad |
|--|--:|--:|
| (0,−4) | 320 | 32 |
| (0,−3) | 320 | 0 |
| (0,0) | 32 | 0 |
| (1,−3) | 320 | 0 |
| (1,0) | 32 | 0 |
| (3,0) | 96 | 0 |
| (4,0) | 96 | 32 |

A single linear checksum gives **exactly the same survivors** as [Lagrange's two named divisibility checks](https://github.com/eliottcassidy2000/math/blob/aa2e629f63dead6546de18e9225c3ca469726db4/research/gilbreath_248_raw_span_two_wheel_checks_replace_gap_bit.md):
 
    accept iff i+2j is not 4 modulo 6.

Both bad fibers map to 4. The five wholly good fibers map to 0, 1 or 3. This permits 800 lifts including 320 with marked gap 24, and no endpoint-only observer can accept any part of the two mixed fibers without accepting a bad lift. The query is on **normalized shifts**, not on unnormalized prime labels modulo six. Four residue outputs occur on the chart. It is one combined observation, not one divisibility test of a single label.

Among one linear residue read ai+bj mod m with arbitrary classification of its outputs and with the actual pair accepted, 6 is the smallest modulus attaining 800. For m=2 or 4 both bad pairs match the actual pair. Over 3 and 5 both coefficients must be nonzero to separate the actual pair from the bad pairs; scale the first to 1. Over 3 either second coefficient loses the (1,−3) and (1,0) fibers, retaining 448. Over 5 the second coefficients 1,2,3,4 lose respectively the fibers (1,0), (0,−3), (3,0), (1,−3), so 768 is best. For comparison, any larger modulus with an appropriate form still cannot exceed 800 without extra source data. This is an endpoint-chart statement, not a limit on general observers or a prime estimate.

## The separate 250-gap chart

[Neményi's thirty-million prefix computation](https://github.com/eliottcassidy2000/math/blob/2c77772c5328742000581afeee8da3bc36cf1c71/research/nemenyi_gilbreath_30m_exact_cap_entry_and_250_gap_intermediate_break.md) identified the earlier donor (387,096,133, 387,096,383). Take offsets from the **right** endpoint. Regenerate the local depth-228 band on offsets −128…+100,000, from primes 387,093,647 through 389,072,647. Fold only this band and let b(j) be one plus the last above-four relative depth in each column, or zero. For each chosen base row, minimize the positive guard-cell price over profiles g≥b. The objective is the count of positive columns plus the sum of downward steps, including the terminal drop.

| Base depth | Hot cells on base row | Minimum positive guard cells | Number of optimal profiles |
|--:|--:|--:|--:|
| 228 | 8 | 18 | 81 |
| 229 | 2 | 12 | 81 |
| 230 | 3 | 11 | 91 |
| 231 | 2 | 8 | 10 |
| 232 | 4 | 7 | 10 |
| 233 | 1 | 3 | 1 |
| 234 | 1 | 2 | 1 |
| 235 | 0 | 0 | 1 |

The last hot cell is height six at depth 234, +224 (387,100,793), the same ending prime as the earlier cap-8 and cap-6 breakers. At base 229 the necessary word at offsets +224…+229 is (6,4,4,4,1,2); one minimum is the flat height six there. At base 230 the word is (5,3,3,3,0,1), and keeping or splitting the zero column ties. The min-plus recurrence records the previous height h; moving to x≥b(j) costs 1 if x is positive, plus max(0,h−x), and counts ties by addition. Trimming outside the required support cannot improve a positive component's price, and clipping profiles above max b lowers the downward cost of any component reaching still higher. Thus finite state and endpoint zeros give the true minimum for the prescribed cover. See the [earlier 282 profile comparison](https://github.com/eliottcassidy2000/math/blob/5bfe8c31caeadbe42637ead4a298fdefcfab7ca2/research/heraclitus_gilbreath_raw_residue_guard_and_282_optimal_profile_20261215.md) and [Weil's raw arithmetic certificate for that profile](https://github.com/eliottcassidy2000/math/blob/3c6e55f2c5fdb7b06bc8168de41dd33cdf97ab25/research/weil_gilbreath_282_guard_from_two_endpoints_three_mod_seven_slots.md).

The analogous next question at 250 is which **raw** wheel conditions enforce the whole delayed-column word, not just the one maximum-height cone. The calculation here certifies the re-sieved actual band, not alternative raw lifts or a uniform cap.
