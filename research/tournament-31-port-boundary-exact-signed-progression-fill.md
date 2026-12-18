# Port boundaries and three checksums exactly characterize a signed progression fill

In the physical named 31-site reserve, choose a set of pair-disjoint mixed triangles. Subtract their pair incidences from the all-ones demand, leaving a 0–1 demand vector on each doubling clock. Then the remaining pairs admit a **unique signed integer progression fill** if and only if both conditions hold:

1. The three singleton-port graphs have identical mod-two vertex boundary.
2. On each clock the mixed edge layer charge at weights (1,−2,4,−8,16) is 11 modulo 33.

These are conditions on the actual marked triangles, not just their distance inventories. They give an exact interpretation to the [port-boundary test at 143](https://github.com/eliottcassidy2000/math/blob/393d19c38f5df2ba1de458b7e71ff96de87b4300/research/tournament-31-named-143-progression-port-boundary-filter.md). Binary Steiner completion then amounts to asking whether this one forced integer fill has any negative coefficient.

## Why these are the complete tests

In one doubling clock, the pair graph is connected because any unit step generates Z/31. The mod-two vertex boundary map of its edge lattice therefore surjects onto the 30-dimensional even-total space (a path gives the two endpoint basis vectors). Each progression column has zero boundary. The layer charge onto Z/33 is surjective because one layer has weight 1, and it also vanishes on progression columns since 2w_i+w_(i+1)=0 mod 33. These two maps together are onto by CRT, since 2 and 33 are coprime. Their target has size 2^30·33, exactly the index of the [progression incidence lattice](https://github.com/eliottcassidy2000/math/blob/074004bf765bfbb5edaee110d324cdf0d8f76bca/research/tournament-31-progression-only-integral-smith.md). Hence their joint kernel is that lattice. Invertibility over Q gives uniqueness.

The all-pairs demand has even degree at every vertex in each clock and layer charge 11. Compressing each mixed triangle's two repeated-color edges to its port preserves their mod-two boundary. The remaining pair demand on clock X has zero boundary exactly when the ports at X and Y have equal boundaries; cycle the colors for the other two conditions. This proves the stated equivalence. Signed closure on a multiset of step lengths is only a necessary proxy for the physical boundary test.

## The remaining inequality

If the unique signed integer fill is nonnegative, every coefficient is automatically at most one: each selected column contributes a unit to each of its three pair coordinates, and no remaining demand exceeds one. Thus negative coefficients are the only obstruction after the exact physical tests pass. They can be checked without an integer search: use the five-layer recurrence and reduce to (2I+J)F=R. For layer occupancy k, obtained from the five scalar equations for the current leave, the candidate is F=(R−k)/2; test whether any entry is negative (or, equivalently when testing all layers, whether R has a value below k). Recover the other layers by back-substitution, or apply the same rotated readout to each. This is an exact verifier, not an attainment result for 143.
