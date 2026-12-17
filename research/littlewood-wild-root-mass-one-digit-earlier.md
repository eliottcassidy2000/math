# One digit earlier for sharp split-wild root mass

The [balanced-root argument](https://github.com/eliottcassidy2000/absolute-shtuka/blob/a4fb289dec3bedcdd1dc018d3c1327ec0bd59aa4/sources/project11-split-wild-sharp-root-mass-and-height-trade.md) attains the sharp mass p^(ep) once p^(e−1)≥n, for a passing inventory of n nonzero roots. A one-digit refinement attains it already at depth 2 for the optimal 415-root inventory at 23. It needs two distinct normalized root residues, which the [inventory](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b847f9fb5db2b79f101df31326e857393adf3375/sources/project11-fully-split-wild-determinant-minimum-at-twenty-three.md) has.

Fix an odd p≥5, e≥2, and a passing split inventory. As in the balanced-root argument apply a unit dilation so the intended normalized first sum is M=p^(e(p−1)) modulo pM. Put B=p^(e(p−2)), one digit below the old step. Take representatives v_i∈[1,B] of the nonzero normalized roots modulo B, leaving degree-padding zeros fixed. Their sum is ≤nB; the integral deficit k=(M−Σv_i)/B is at least p^e−n. The higher normalized moments j≥3 are already unchanged modulo their required p^(e(p−j)+1), since e(p−2)≥e(p−3)+1. The degree-p elementary sum mod p is unchanged. Only the second moment may change. Making v_i→v_i+B t_i asks for
```
Σt_i = k,     Σ v_i t_i = C mod p,
```
where C is the known difference in second sums divided by 2B modulo p. The quadratic increment term B²t_i² vanishes mod pB.

If k≥p−1, first allocate any k−(p−1) increments. The last p−1 increments can be shared between two slots with distinct v_i mod p: as one slot receives 0,…,p−1 increments, the linear correction runs through the whole field. Thus p^e−n≥p−1 suffices for positivity and exact mass. The initial k−(p−1) increments can also be distributed almost evenly to give the elementary peak bound p^e(M/n+pB) (where p^e is the actual-root scaling). Equality of the required first sum and higher moments preserves the same determinant by Newton's identities through degree p−1; degree p and the filler zeros stay as before. The lower bound on root mass is unchanged.

At p=23, e=2, n=415, we have k≥529−415=114, comfortably above 22. Thus all 415 nonzero roots can be positive with total exactly 23^46 at depth 2. This proof does not close depth 1, where the same digit change no longer leaves the third moment alone. These are root bounds in the split interface, not a terminal witness.
