# Exact prefix decoding from cut history plus interval parity

[Interval jump parity](https://github.com/eliottcassidy2000/math/blob/5c16844e8dfbd541e0af2b78175ab8fa3c3aef77/research/metagraph_interval_triangle_flux_smith_tower_20261213.md) reconstructs adjacent chord XORs in each span, leaving one overall toggle per span. Combine it with the [two-sided first-arrival history](https://github.com/eliottcassidy2000/math/blob/df66ca2fed80fd29ab0ebe8464ab9104ebcacfd7/research/tournament_topology_colored_geodesics_and_cut_history_inverse_20261213.md) on a marked spine.

**Exact rule.** At a cut which has not yet seen both colors at the start of a span, look at the bank of chords of that span crossing the cut. The interval-parity data says whether the bank is uniform or mixed, independently of the toggle. If mixed, both choices settle the cut and are equivalent. If uniform, the history identifies the color, because the missing color either first appears or does not. When neither color was seen yet, the history identifies the first arrival outright. Thus any uniform bank on a still-unsettled cut determines the single toggle for that whole span. Already settled cuts cannot constrain it. This criterion is independent across spans since the earlier color sets themselves are in the history. The remaining toggles are genuinely free.

Let L be the last span at which any cut settles. Any cut settling at L had uniform banks at every earlier span, so every toggle at spans 2,…,L−1 is determined. At L apply the bank test above; every later toggle is free. So the fiber has 2^(n−1−L) charts if the L-toggle is determined and 2^(n−L) otherwise. One chord anchor per unresolved span is necessary and sufficient for the particular joint observation, even with adaptive probes.

For n≥4 the end cut has exactly one chord at span two and one at span three, and could not be settled before span three. Thus both spans are always determined. Alternating the span-two row and choosing the span-three end chords opposite the respective earlier end bits makes all cuts settle at span three; all later toggles are free. This is possible for n≥5 (the two end span-three chords are distinct) and proves the sharp worst-case remaining budget n−4 for n≥4, versus n−2 for parity alone.

Enumerating all marked charts through order seven gives the following counts of distinct joint observations / maximum fibers:
    3: 2 / 1
    4: 8 / 1
    5: 56 / 2
    6: 676 / 4
    7: 14664 / 8
In every case each observed fiber has exactly the predicted size. The model retains an ordered history, not a further quotient by global complementation or isomorphism.
