# The 82-wrap raw pentagon cannot be shortened without changing its coefficient chart

Fix [the five 82-wrap coefficients and their two rail shifts](https://github.com/eliottcassidy2000/math/blob/fe4b0b8bd0900913d4a146fe5a933bc174d2145f/research/collatz-literal-raw-pentagon-82-wraps.md):
`a=(16,21,26,36,41)`, `m_i=a_i M-d_i`, with plus offsets (7,6,5,3,2) and minus offsets 12 minus those. Ask for a raw pentagon on the same five scales, allowing any cyclic order, any physical product, a known complement per row, and even a fixed baseline choice of smaller or larger independently at each scale. Then **82 wraps is exact on this chart**, for sufficiently large M on either rail. The supplied 82-wrap witness works with all five smaller orders. This does not contradict the [62-wrap construction on a different chart](https://github.com/eliottcassidy2000/math/blob/39000beec24b2a875f35b35cb99b8c1800acdf68/research/collatz-isolated-raw-pentagon-32-to-62-wrap-bracket.md), which changes the coefficients and uses one upper member.

## Only one neighbor for coefficient 41 below the cap

A product that distinguishes the pair at a_i through one of its first 81 wraps lies in the interval
```
[j a_i M − j d_i, j a_i M + j(12−d_i)).
```
For sufficiently large M, intervals with different integer leading coefficients cannot intersect, since offsets are bounded. To hit coefficient 41 and another scale, the leading product coefficient c must be a common multiple. Under P<82 min_i m_i, the only candidates touching 41 are:

| Other coefficient | Possible leading product coefficient(s) |
| --- | --- |
| 16 | 656 |
| 21 | 861 |
| 26 | 1066 |
| 36 | none |

The next multiple for 16 is 1312=82·16. Its strip at coefficient 16 starts at exactly 82 m_16, outside the strict cap, regardless of the rail. The other next multiples are strictly larger.

At c=656 the silent coefficients are 21,26,36. None divides c, so each has the same quotient floor in both rival tables, independent of which integer offset within the candidate cell strip is used. Those three floors are (31,25,18), with unequal parity. At c=1066 the silent coefficients are 16,21,36, whose floors are (66,50,29), again of unequal parity. Therefore a known row complement cannot make either row constant on its nonendpoints, regardless of which member was chosen as baseline at the endpoints or at the silent scales. Only the edge to coefficient 21 can survive. A pentagon needs a second edge at 41.

This proof does not loosen the one-cell condition or assume cells are centered at exactly cM. In fact it excludes all real offsets before asking whether the products factor inside the common square. To improve the cap with all lower baselines, a new coefficient chart (or a construction not of this form) is necessary.
