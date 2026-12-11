# Odd-time Rule 30 beats repetition at distance four

[Nemenyi's repetition limits](https://github.com/eliottcassidy2000/math/commit/6db675e9605687144d6412de14dc4bb5c26e0096) leave odd time and distance δ≥4 open. At width three and time seven the exact optimum is ceil(11δ/4) slots for every positive δ, in the same marked, fixed, per-read-fault model. Distance four costs eleven, not twelve. More generally every odd-time width-w bank costs at least (w−2)δ+ceil(7δ/4). This lower bound need not be attained at greater width.

**A weighted two-restriction certificate.** In the width-three configuration use seeds 0,…,7 with inward numbering from the right rim. Shift all by w−3 to apply inside width w. Within each of the restrictions {0,2,4,6} and {1,3,5,7}, the compulsory coordinates 0,…,w−3 agree. On their complementary fringe of coordinates j≥1 in width-three numbering, charge a read by one fourth each for separating pairs (2,4),(2,6),(4,6), and one half each for separating (1,3),(1,5). A bank of min distance δ must amass total charge at least 7δ/4.

Each fringe read costs at most one unit of this charge. For j≥3, write a for the common value at seeds 2,3 and b for the common value at seeds 4,5,6; these equalities follow from the alternating bottom triples and their shift. If a=b, only the two half-charges may contribute, total ≤1. If different, the three even restrictions contribute 1/2 and the two odd restrictions exactly 1/2. For j=1 and 2, the odd-time bottom triple computation gives respectively column masks 102 and 30 on labels 0 through 7; each has charge 1. The mandatory rim requires δ copies of each of its w−2 coordinates, yielding the asserted lower bound.

**Eleven slots.** At t=7 the eight integer outputs in inward coordinates, seed labels 0…7, are 0,28479,56958,56957,113916,113915,113914,102849. Read the multiset [0,0,0,0,1,1,2,2,8,13,16]. Among the 28 pairs, distances 4,6,8,10 occur 11,7,7,3 times. Four-copy distance blocks and ordinary right-window repetition for the 0–3 residual distance give ceil(11δ/4) slots, matching the lower bound. The model corrects or detects faults per slot, not a corrupted physical cell seen repeatedly.

The same construction by column *types* works in direct exact replay at all 509 odd times from 7 to 1023: use the same multiplicities on 0,1,2 and choose any positions with masks 114,130,240. Their locations vary. No all-odd-time or larger-width attainment is claimed.

## Larger exact witnesses

Integer covering search gives all-distance optimal examples at widths four and five as well:
| w | t | Fringe multiset (inward indices) |
|---:|---:|---|
| 4 | 13 | 2,2,3,3,9,13,29 |
| 5 | 65 | 3,3,4,4,56,69,111 |

In each case give four slots to each compulsory coordinate 0,…,w−3. Directly encoding every seed and counting all pair distances gives minimum 4, hence 15 or 19 total slots respectively. Width four has distance multiplicities {4:24,6:24,8:30,10:22,12:12,14:8}; width five has 46 minimum-distance pairs among 496. By combining these distance-four banks with right-window repetition for residual distance 0–3, the lower bound is attained for every δ at both boards. The optimization search is not used as a proof of minimality: only the verified physical columns and the uniform weighted lower bound are needed.
