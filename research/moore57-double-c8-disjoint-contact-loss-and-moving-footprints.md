# The double-C8 switch forces disjoint contact losses

2026-12-16. This sharpens [the fixed-grid lift veto](https://github.com/eliottcassidy2000/math/blob/32b6a620a131d18a59e7238959dfc9e158d1507f/research/moore57-double-c8-directional-grid-contacts-veto.md) using [the same-sign common-neighbor observation](https://github.com/eliottcassidy2000/math/blob/9fabc5f045ef05f607b355dea4ce05d287e914fe/research/moore57-double-eight-cycle-exterior-and-contact-footprint.md). Compare two hypothetical 90-site equality completions with the support anchors and five-anchor blocks named and identical, preserving cross degrees. Suppose the cross-packet graph changes by the classified double-C8 parity alias; the two-packet grid is allowed to move.

**At least 80 different named grid cells lose a five-packet contact.** On each shore at least 64 different cells lose a contact, with no coincidences among the eight affected packets of that shore. On either shore at least ten of those 64 cells must also have a changed named grid footprint on that shore. Thus a putative lift cannot hide its changes entirely in five-packet contacts, even if one permits grid changes elsewhere.

## No coincidences on one shore

Each affected packet loses at least eight distinct grid neighbors, one at each lost directional coverage label. Two affected packets of one sign whose anchor blocks meet already share that support anchor. The only disjoint pairs are consecutive vertices in one of the two disjointness four-cycles. Such a pair already shares an opposite five-packet neighbor in the old C8: an 8-cycle viewed on one shore gives the four adjacency pairs of its shore cycle, and all those pairs must be disjoint blocks. The four pairs exhaust the disjointness four-cycle. Thus every pair on this shore already shares its unique possible common neighbor within the marked data. None can share an old grid neighbor. The same is true in the new graph for the gains.

Across the two shores, a cell in the intersection of the two loss sets yields a specific opposite packet pair. No such pair can be used twice; also, the 16 old cross edges among the affected packets cannot have a common grid neighbor (triangle rule). The intersection therefore has at most 64-16=48 cells. Hence the union of the loss sets has at least 64+64-48=80 cells.

## Where the grid itself must move

For a named grid cell, its same-shore footprint is the set of support anchors on that shore matched to a grid neighbor of the cell in the two-step support ledger. It is determined by named grid adjacency. If this footprint stays unchanged but the cell loses a five-packet on that shore, its old and new five-packet blocks partition the same complementary support sites; block linearity forces at least five old blocks and five new ones. Thus the old cell is a high target of that shore in the signed defect ledger of the fixed-grid veto, even if the named grid changes elsewhere.

For any t such high targets the cited source tariff yields total defect at least
```
12t + 23t - (2/5) binom(t,2).
```
This bound uses only old-grid neighborhoods and distinct target pairs, not equality of the overall grids. For t=55 it equals 1331, already above the full budget 1320. Therefore among 64 losing cells on either shore at least ten cannot keep that shore's named grid footprint. If the grid is entirely fixed, one can charge all 64: the lower bound is 1433.6, hence at least 1434 integer defect units, sharpening 1344. These are comparisons of hypothetical layouts, not an exclusion of the underlying 90-site word or degree 57.
