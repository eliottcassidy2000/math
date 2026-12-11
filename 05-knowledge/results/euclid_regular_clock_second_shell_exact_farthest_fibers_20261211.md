# Exact farthest-fiber count in the second regular-clock shell

Use [Hadamard's winding ledger](https://github.com/eliottcassidy2000/math/blob/377b9cffa4903e67bd672c128e029405e41f8264/05-knowledge/results/hadamard_regular_tournament_certificate_exact_circular_stability_20261211.md) for regular tournaments in a fixed labeled order on odd n≥5, compared with the consecutive-step clock. At excess E=2, the exact maximum Hamming disagreement count with the reference clock is
```
m_max = 2 floor(2n/3).
```
The number of labeled states attaining it is:
| n | Farthest states |
|---|---:|
| n≡0 (mod 3) | 3 |
| n≡2 (mod 3), n≥11 | 2n |
| n≡1 (mod 3), n≥13 | n(2n+1)/3 |
| 5, 7 | 5, 28 respectively |

**Weighted intervals.** Disagreement arcs in the reference clock are balanced, and their costs are n−2d for steps d=1,…,(n−1)/2, with sum nE. In coordinates x↦−2x mod n, each cost is the forward interval length. An interval crosses one cut per unit length. Balance is equivalent to equal cut occupancy, so exactly two intervals cover every cut. There is at most one interval of a given length at each starting site. In particular m is even, and cost is at least 3m−2n (only n length-one arcs), giving the upper bound.

Set b=ceil(n/3), a=3b−n. Use b length-three intervals, with cyclic gaps 2 or 3 between their starts, and exactly a gaps of length two. Their coverage at every cut is one or two. Fill the cuts of coverage one with unit intervals. This makes a legitimate balanced disagreement set and attains m_max.

**Counting the extremizers.** Let A be the number of omitted unit intervals. At the maximum the remaining slack condition is
```
A + #(length 5) + 2 #(length 7) = a,
```
and no larger lengths occur. The nonunit intervals cover all cuts, doubling exactly A cuts. When they all have length 3, their b cyclic gaps sum to n and each is in {1,2,3}. Their total gap deficit from 3 is a≤2, which excludes three simultaneous starts in a length-three window and makes every such choice valid. There are n/b·[x^a](1+x+x²)^b labeled choices, by marking a start and then dividing out its b possible marks.

If A=0 the nonunit intervals tile the circle. At a=1, the additional case of one length-five interval supplies n choices. At a=2, write ℓ=(n−4)/3; a tiling with two length-five intervals contributes n(ℓ−1)/2 when feasible, and one length-seven interval contributes n when legal. The remaining case A=1 at a=2 has one length-five interval and (n−1)/3 nonunit intervals total. Only one unit cut overlaps, so no interval can be entirely contained in another (all lengths at least three). In cyclic start order each gap equals the preceding interval length, except for one gap shorter by one. Choose the length-five start and the shortened gap, giving n(n−1)/3 layouts. Sum all these cases and exclude unavailable lengths at n=5 and n=7 to obtain the table.

Exact interval enumeration agreed at n=5,7,9,11,13,15,17,19, including each omitted-unit/length-five/length-seven case separately. This counts only farthest states within E=2, not the entire second shell already counted by the pending register.
