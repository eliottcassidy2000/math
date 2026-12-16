# Why a quartic is necessary at the million-width octic cutoff

The [signed quartic capacity proof](https://github.com/eliottcassidy2000/math/blob/23d5cf61bc5d5b43b56812d9a3f5aa23251ada6f/research/gilbreath-octic-million-width-signed-quartic-capacity.md) excludes shape (64,128) at width 1,048,576. Degree four is genuinely needed on the **fractional signed-capacity side**. At the centered translation, all four parity/lone-sign types are strictly feasible for the first four power moments (degrees 0 through 3). Each has a signed bank of four constant slabs, with weights of absolute value less than 89/100. The same single even quartic excludes all four when degree four is added. This is a strict separation of two relaxations, not an assertion of a physical subset for the cubic data.

Use \(b=131072\) and \(a=130976+e\), \(e=0,1\). The four touched slots are \(65488,65520,65552,65584\) for either parity. Exclude them from the available set \(J\), and partition \(J\) at \(0,16384,65536,114688,131072\). In power order zero through four the signed jet \(2\sum_{j\in{\rm flipped}}j^k-\sum_{j\in J}j^k\) is as follows; \(+\) means the first two lone partners are positive and the last two negative, and \(−\) is the reversal.

| e, sign | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| 0,+ | −65792 | −4311728192 | −282572377361248 | −18518596914323242880 | −1213630535997209611480720 |
| 0,− | −65280 | −4278173632 | −280373337022624 | −18374480016845979520 | −1204185651034372602502528 |
| 1,+ | −65792 | −4311760832 | −282576655551328 | −18519017477562581120 | −1213667285381104008572560 |
| 1,− | −65280 | −4278206528 | −280377648767136 | −18374903878620659840 | −1204222688648763410390400 |

The entries are obtained by translating the local jet as in the linked source and converting binomial to power moments. For a replay of feasibility take column l of a matrix M to be the sums of powers \(0,1,2,3\) on slab l excluding touched slots. Solve for the displayed first four entries by Cramer's rule. The common positive determinant is
\[
19668198039700746772238550018150418980852989952.
\]
Checking \(100|\det M_l|<89\det M\) certifies all 16 weights. In decimals the positive-lone case is near \((.6454,-.8844,-.8845,.6454)\), and the negative-lone case near \((.6404,-.8775,-.8776,.6404)\). Because the four slab moment columns are independent and the weights are strictly interior, no nonzero linear inequality implied by cubic fractional capacity can separate these targets.

For the fourth-degree test put \(t=2j/b-1\) and use \(Q(t)=1000-3812t^2+3170t^4\). The upper bound \(\sum_{0\le j<b}|b^4Q(2j/b-1)|\), even including all excluded slots, is
\[
16160925994733810392104623360.
\]
The absolute demand from the signed jets is 19418363611845846449756123648 for either parity of the positive-lone chart and 19267247964515620458363924480 for either parity of the negative-lone chart. Thus even this inflated cap is exceeded by more than 19%. Both values can be checked with integer coefficients by using \(b^4Q=1000b^4-3812b^2(2j-b)^2+3170(2j-b)^4\).

This illustrates why a cubic separator cannot replace the quartic even at a single centered placement. The two gap shapes that survive the full fractional tests require a different, integral-subset argument. No prime-gap realization or wall assertion is made.
