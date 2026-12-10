# Concentrating the chart debt forces distinct projected cofactors

December 10, 2026. The [five-label primary switch](erdos7_five_label_exception_primary_switch_erdos_20261210.md) gives a lower bound on distinct-original collision debt after deleting the 5 and 7 coordinates on one exceptional ternary leaf. It does not assert that the collisions occur at distinct projected cofactors. A compression bound gives that missing implication:

| Exceptional extras | Minimum number of distinct projected cores that collide on some chart | If no such original cofactor is bare |
|---|---:|---:|
| (5,5,7,7,q) | 3 | 4 |
| (5,5,7,35,35) | 4 | 7 |

In the first case, if there are exactly three colliding cores then at least two have a bare original cofactor. In the second, if there are exactly four then at least three are bare. Here bare means that among the live original 3-free cofactors stripping to d there is the cofactor d itself, with no factor 5 or 7. These are necessary conditions on the exceptional shallow ternary leaf, with no cap on the 5- or 7-adic depths.

## Compression

For each projected core d>1, retain distinct originals 5^a 7^b d, one per exponent pair. An original is present on a full 5,7 chart when its 5^a and 7^b residues match. For one original with several labels, presence would be a union of rectangles, so first account for the exceptional repeated original as follows. In the first exception, any q-original has two labels; take the union by keeping one rectangle and allowing the other label as a separate error. Instead of charging a new error, one can choose the kept label consistently **unless** both q-rectangles appear on different charts; the correction below handles that case directly. In the 35,35 case all repeated originals are smooth and absent on the selected charts.

For a core consisting of single rectangles, let k_d be its number present and h_d=(k_d−1)_+. On any chart event E of mass δ, and for any t≥0,

    ∫_E h_d ≤ tδ + ∫ (h_d−t)_+.

The last integral is maximized by aligning every residue of each prime along a common branch. Work in the finite coordinate spaces at the largest used depths, ordered by low digit first. At fixed 7-coordinate, sort the binary membership indicators of all 5-cylinders simultaneously: on each adjacent pair put their coordinatewise max first and min second. At an exchange the two membership counts preserve their sum and spread farther apart, so any convex function of the count increases in sum. This holds in every 7-slice simultaneously, since the exchanges can be made on the 5-sets before restricting the slice. After sorting every 5-set is an initial segment of its own size, hence all are cylinders on the zero branch. Do the same for the 7-coordinate. Apply this with the convex function u↦((u−1)_+−t)_+. Adding all unused exponent pairs in the aligned model increases the bound and permits unrestricted depths.

The resulting universal random variable for h_d is (U−1)_+ if bare, (U−2)_+ if not, where U=(A+1)(B+1), with independent P(A≥a)=5^(−a) and P(B≥b)=7^(−b). Thus E[U]=35/24, P(U=1)=24/35, and P(U=2)=288/1225. These give exact stop-loss values at the only thresholds needed.

## Handling both rectangles of the exceptional q

In the first pattern the only potentially repeated nonsmooth original is q. Its two chart cylinders are either identical or disjoint, since both use the same pair of exponents. In the identical case one rectangle represents its presence. In the disjoint case use the following exchange of one unit of debt.

For distinct residues at a prime, the two labels cannot ever be simultaneously active. On the selected charts, there is then **no** same-original extra, so the required distinct-original debt increases from seven to eight. For the exceptional core use the elementary saturation bound: restoring one of the two rectangles as a separate original increases the maximum upper-slice integral by at most δ, since at every chart it adds at most one to h_d. Remove the second rectangle before compression; the debt needed after removal is at least seven on the same charts. In the case the two labels have the same chart residue, one rectangle represents their presence exactly and seven is already the right bound. If q has no chart condition, or is smooth and absent on E, the ordinary seven bound applies as well. Thus in all cases there is a common family of *single rectangles*, one per surviving original exponent pair, whose debt on E is at least seven. The family uses only actual originals, so any lower bound on colliding cores also applies to the original family.

## Exact inequalities

Write r_b and r_n for the numbers of colliding cores with and without a bare original. In the first pattern take δ=307/4200 and debt seven. Use t=2 for bare cores and t=1 for nonbare cores. The bound above gives

    1241/5880 · r_b + 169/1225 · r_n ≥ 7·307/4200.

In the second pattern take δ=19/168 and debt eight; use t=1 for bare cores and t=0 for nonbare cores. This gives

    9/35 · r_b + 121/840 · r_n ≥ 8·19/168.

For instance the common stop-loss term in the first inequality is E[(U−3)_+]=35/24−3+2P(U=1)+P(U=2). The one in the second is E[(U−2)_+]=35/24−2+P(U=1). Summing the per-core bounds proves the displayed inequalities and the stated integer consequences. The compression uses the distribution of collision mass on a specified fraction of charts rather than merely dividing the mean debt by the largest mean capacity of one core.
