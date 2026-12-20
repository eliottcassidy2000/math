# A column-load obstruction for the 23-lane QR frame

Use the [23-lane residual join](https://github.com/eliottcassidy2000/math/blob/5397105e0bf75726c94d8724923be33bdc170995/research/euler-elliptic-four-erasure-23-three-single-ports-excluded.md) at its remaining weight profiles: nine named rows, m=7, 8 or 9 rows of weight seven, others of weight six. Their pairwise intersections have size at most two, or at most one when one row has weight six. Then every column occurs in at most **5, 6, 7** named rows, respectively. Consequently **no inside port has functional equal to outside parity**. This excludes the 94 forced-parity same-port pairs analytically after the existing pair census, and restricts all other occupied ports. It does not exclude a 23-lane bank.

## Load and missing-port counts

There are 54+m incidences. For a column of load d, balance the remaining 54+m−d incidences among 22 columns. Writing 54+m−d=22q+r, convexity from the exchange (a,b)→(a−1,b+1) for a≥b+2 gives

    C(d,2)+22 C(q,2)+rq ≤ Σ_i C(load_i,2) ≤ 36+C(m,2).

The right side counts each pair once with an extra unit for two seven-rows. Direct substitution for d=0,...,9 gives ceilings 5,6,8. Only m=9,d=8 needs a further test. Both inequalities then tie at 72. All other columns have loads 2 or 3, and every pair of rows has intersection 2. But the one row missing the heavy column has just seven columns of load at most three. Its total intersection with the other eight rows is at most 14 instead of the required 16. So d≤7 at m=9.

Fix a pinned seven-row with seven inside coordinates and let p(t) be parity of the outside codeword t. For inside coordinate i let L_i(t) be the parity on its *other* six inside coordinates. It is independent of the lift since toggling the pinned row flips those six. For every named seven-row, its i-th bit equals 1+p(t)+L_i(t). If L_i=p, all seven-rows occupy the column, contradicting load≤m−2. In fact at least two of the other named seven-rows evaluate to one under L_i+p, for **every** i. The pinned row itself always occupies i and makes zero contribution to this test.

The [same-port parity census](https://github.com/eliottcassidy2000/math/blob/dbaf5c5fe0c83d20113e008b4db802f8f817ac22/research/elliptic-four-erasure-23-qr-port-parity-collisions.md) has 94 pairs forcing p and 104 allowing one alternative. The former are immediately impossible; for each of the latter the alternative is mandatory. The next finite test is to carry these *named* missing-port counts jointly with the lower bounds on double intersections, not to use only a total count of seven-rows. This is a readout obstruction, not a statement about elliptic rational ranks.

| m | global pair cap | first d killed by convexity | final d cap |
| --: | --: | --: | --: |
| 7 | 57 | 6 | 5 |
| 8 | 64 | 7 | 6 |
| 9 | 72 | 9 | 7 |
