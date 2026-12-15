# Separating Smith slots recovers all cycle-count thresholds from two depths per slot

The [weighted collision theorem](https://github.com/eliottcassidy2000/math/blob/87d61529139c9f74c7d731f4393365c5b2d46b6c/research/project11-weighted-cycle-last-precision-collision.md) obtains the cycle count from the saturated slope if every label has the same rank. In unequal rank the slope instead sums the minimum ranks on the cycles. There is an exact way to design a **marked diagnostic copy** that makes each contribution separately visible and, in particular, recovers cycle count as long as all labels have positive rank.

Pad the known profiles by infinite valuations, order the slots by increasing valuation within each label, and let M be the largest finite valuation. On a diagnostic copy only, replace each finite valuation a_(i,k) by a_(i,k)+(k−1)(M+2), preserving every absent slot. Retain the same hidden return matching in both copies. This is a model in which one may rescale marked slots in an integral block before reading; it is not a change to the supplied source chart. Choose any Smith bases in which the slots are marked and perform the diagonal scaling there. Since the offsets are increasing, the new slot order is exactly the old one, including missing tails.

For each k write T_k=(k−1)(M+2). Take the difference of the diagnostic savings at consecutive precisions T_k+M and T_k+M+1 (precision 0 is interpreted as zero). Every finite slot with index at most k has reached its linear region on this increment; every higher slot is still off. From the cycle bottleneck formula the difference is
```
s_k = sum_C min(k, min_{i in C} rank(i)).
```
Thus s_k−s_(k−1) is the number of cycles all of whose labels carry at least k slots. This recovers the entire minimum-rank census; taking first differences of that census recovers the exact number at each minimum rank. In particular s_1=c whenever every label has positive rank. It is enough to read two depths for this count; the later reads only determine its refinement. Known total-edge contributions can be subtracted before taking differences.

For contrast, the unmodified saturated slope genuinely can miss cycle count even with positive ranks. Take three rank-one and three rank-two labels, all finite valuations zero. Use the two-cycle partition {all three rank-one}, {all three rank-two} (slope 3) versus three mixed pairs (slope 3). Since valuations are zero, the entire unmodified precision profile agrees, not just the saturated slope.

The logic here is the same separation of marks and budgets that appears in the [nested 27-link bank](https://github.com/eliottcassidy2000/math/blob/e6f9d0b127c50b89a28798ae38b71803f073a7a6/research/project11-pencil-nested-erasure-bank-same-27-links.md): leave the physical matching labels unchanged, change only what is charged in an individual slot. This is a diagnostic construction, not a replacement for the fixed-slot precision obstruction when one cannot change the edge packets.
