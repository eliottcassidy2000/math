# Thirteen-wheel shadow bills with two moments

The high-row chain tariff has an exact simultaneous fractional minimum when both degree and pair-overlap totals are held fixed. This adds a constraint for the nonuniform 196-row search; it does not change the bracket 166–196.

Use the notation of the [196 certificate](https://github.com/eliottcassidy2000/math/blob/23701cc2fe947ab11f8b168e3f2cea5a05d07edb/research/gilbreath-thirteen-wheel-capacity-196-joint-shadow-surplus.md). For each high row put (d=w-7), with (0\le d\le4). Let (y) be the number of high rows, (E=\sum d=V-7y), and (J=\sum\binom d2). The new point is that (J) is not free once the intersections are chosen: if (b_{ij}) counts high rows containing both named coordinates, then
```
J = sum_{i<j} b_ij - 21y - 7E.
```
This is the identity C(7+d,2)=21+7d+C(d,2). The complement has the corresponding formula with its own high counts and intersections.

## Exact common minimum

In thirty-fifths of a shadow, the corrected tariffs for 00, 10+01, 11 are
```
d=0      0      0    525
d=1   2030   1400      0
d=2   6090   7560    900
d=3  15855  25830   5850
d=4  47495  88550  26400
```
For a slice with t named ones, the contributing deleted row contains t named ones or t+1 named ones with one deleted. In both cases the remaining unnamed rank is w−1−t. In particular weight seven pays nothing extra in 10 or 01. The table is a chain-count lower bound, not a measurement of the actual shadow.

For E>0 choose k in {1,2,3} with k−1 ≤ 2J/E ≤ k. The same fractional inventory minimizes all three columns simultaneously:
```
n_(k+1) = [2J-(k-1)E]/(k+1)
n_k     = [kE-2J]/k
n_0     = y - n_k - n_(k+1).
```
For E=0 all rows have d=0. To prove the claim, interpolate each column at d=0,k,k+1 by A+B d+C C(d,2). Each interpolate lies below its column at all five integers; see the integer replay below. The displayed inventory has the requisite moments and makes all three bounds equalities. Its first two nonzero-rank counts are nonnegative by the rule for k. For the third, `n_0>=0` follows by summing `(d-k)(d-k-1)>=0` over any feasible inventory, since (n_0k(k+1)=\sum(d-k)(d-k-1)). The argument is therefore sharp for the real count relaxation. It need not give an integral or geometrically compatible inventory.

To use this in a shared pair test, keep the same (a,b) in both orientations. For any nonnegative combination of columns let (A,B,C) be its interpolating coefficients. At each pair subtract `C*b` from its available high-shadow slack in the same units. The resulting global supply must be at least `A*y+B*E-C*(21*y+7*E)`. This holds for *each* of the three supporting planes, so no case split on J is required. At (y=100,E=16), increasing J from 0 to 1 raises the required complete bill by 8,215 thirty-fifths, even though the count and total degree don't change.

## Exact replay of the supporting planes

Tuples below are doubled (A,B,C) so no fractional arithmetic is needed.
```js
const T=[[0,0,525],[2030,1400,0],[6090,7560,900],
         [15855,25830,5850],[47495,88550,26400]];
const P=[
 [[0,4060,4060],[0,2800,9520],[1050,-1050,2850]],
 [[0,1610,8960],[0,-2100,19320],[1050,-2800,6350]],
 [[0,-15785,26355],[0,-36890,54110],[1050,-15225,18775]]
];
for(let k=1;k<=3;k++)for(let j=0;j<3;j++)for(let d=0;d<=4;d++){
 const [A,B,C]=P[k-1][j],v=A+B*d+C*d*(d-1)/2,t=2*T[d][j];
 if(v>t || ((d===0||d===k||d===k+1)&&v!==t))throw Error([k,j,d]);
}
```

The two-moment move is analogous to the [finite holonomy shadow ledger](https://github.com/eliottcassidy2000/abstract-structures/commit/537add2843d38a12d51814d3ff708629ede8e3e0), retaining named overlap after a projection; the [tetrahedral overlap certificate](https://github.com/eliottcassidy2000/abstract-structures/commit/6c9d503c518ac56c0d5da70eb4c64cd447de7019) reminds us to use one set of intersection choices; and the [Ferrers rectangle denominator bound](https://github.com/eliottcassidy2000/abstract-structures/commit/e3fa749b88bbfe710eafd5b8d631ebcc8db8d575) suggests preserving quantized costs until the fractional relaxation is explicitly taken. These are research analogies, not equivalences.
