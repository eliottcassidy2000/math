# Changing the prefix mask cannot beat the clean gate at full endpoint pressure

[Kaczynski's endpoint budget](https://github.com/eliottcassidy2000/math/commit/bee581af0f1cab24f40ddee0ce2005ee918754e8) proves that a *fixed repeated* quiet mask cannot improve the 240-edge seed. The following permits a different arbitrary old-edge mask at every coordinate, including nonquiet edges once the schedule has permanently separated the two endpoints.

Let the same old graph G and insertion seed J be used at every coordinate, with m old edges, j new edges and cap B. Assume each old edge has one old page, every new local edge has exactly B old-only pages, no local triangle contains two new edges, and the greatest directed old-edge charge a_X(e) is B−1. Write c for the number of old edges lying on wholly quiet old triangles. Use any sequence of ordered prefix masks Q_i on old edges: a new edge placed at coordinate i requires an old Q_h contact at each earlier h. Then in every finite dimension n, **the largest valid gain is achieved by repeating the full clean-triangle mask**. The infinite limit is j/(m−c). No restriction of the result to masks fixed across axes is needed.

## The two endpoint states

For a tested old product edge, a live endpoint is one whose opposite triangle legs passed all earlier masks. At an axis a live endpoint receives its local directed page charge a_X(e); it remains live exactly if its gate leg belongs to the axis mask. The opposite legs of one old triangle give the two gate bits. As in Kaczynski's formula, once two-new triangles have been excluded, these counts are exact, and arbitrary local old contacts can be combined independently.

**While both-live is reachable, a nonterminal gate can select only wholly clean edges.** If it selected a nonquiet edge, make a local triangle that charges that old edge, then use that gate contact for the other inserted leg at the next axis. Earlier factors can be filled by triangles passing both gates, since both-live is reachable. This produces an extra page for an already saturated new edge. For a quiet gate contact f=uw in triangle uvw, orient the tested old contact uv with side u live. If that side charges a_u>0, or its other side charges a_v>0 at the same test, it still keeps u live and the next axis can add B−1 pages on side u. Either violates the cap. Applying the same test at w forces the whole old triangle quiet. Conversely its edges are always safe.

As long as a mask selects at least two edges of some wholly clean triangle, the both-live state remains reachable. If this state disappears, the switch mask can select at most one edge from each clean triangle, hence at most c/3 edges. From that point on no two future new edges can be in one triangle: at the switch axis they would have needed two gate legs in the same old triangle. Two-new triangles involving an earlier action are already prevented by the earlier quiet gates.

**After the switch, one-live masks can be larger, but they cannot pay back the loss.** In the one-live phase a gate edge f is admissible exactly when it does not continue a positive charge on either endpoint test. A positive charge that persists would again be followed by B−1 at the next axis. But charges on f itself no longer forbid it: the switch already excludes the two-new collision. Let q be the number of such one-live admissible edges. Every nonclean triangle loses at least one of its three edges from this mask: any positive directed charge on a contact bans the other leg through that endpoint. Therefore
```
q ≤ c + 2(m−c)/3.
```
This uses only the local page budget, not the particular 81-point labels.

## Compare the exact prefix gains

With t remaining factors, let S_t(x)=1+x+⋯+x^(t−1). Repeating the clean gate from a both-live state gives the multiplier S_t(c/m), relative to a first-axis insertion gain j/m. Switching immediately gives at most 1+(c/(3m)) S_(t−1)(q/m). For every l≥0,
```
S_l(q/m) ≤ 3 S_l(c/m).
```
Indeed S_l(x)=(1−x^l)/(1−x); when q≥c use 1−(q/m)^l≤1−(c/m)^l and 1−q/m≥(1−c/m)/3; when q<c the bound is immediate. This rules out gain from switching immediately at any suffix. Waiting some number of factors just multiplies the suffix comparison by the nonnegative preceding factors. Reducing a prefix mask without switching cannot improve its count, so the full clean mask is optimal throughout.

For the 240-edge check, m=810, j=240, c=21. There are 69 quiet edges and **67** one-live admissible edges (47 of those are themselves quiet), but a switch would shrink one gate from 21 edges to at most seven. The theorem shows no axis-by-axis mask sequence on that same seed improves the 80/263 limit. A schedule depending on the actual product edge rather than just the axis, or a changing insertion seed, is outside this theorem.
