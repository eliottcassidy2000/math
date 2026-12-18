# The antipodal orbit changes the even-wheel pair budget

The [odd-wheel pair-cut observer](./littlewood-odd-wheel-pair-reader-rotation-budget.md) has a genuinely different even-rim sequel. There are 2a cyclic rim addresses, a≥2, and one fixed hub. Add rotated copies of pair XOR reports and ask for protection at every two-address cut. All ordinary orbits have 2a edges, but antipodal chords have only a. In units of a reports, write the budget q=(2a+1)h+r, 0≤r≤2a. The exact best minimum two-cut is

`(4a−2)h + g(r),  g(0)=g(1)=0,  g(r)=max(r,2r−4) for r≥2.`

For eight rim addresses and a hub, the nine residual gains are 0,0,2,3,4,6,8,10,12; a complete block of nine units (36 physical reports) buys 14 more. One antipodal orbit alone buys no distance at all. Having that short orbit does not mean it protects the hub or has a nonzero seam read.

## Proof

Let z be the spoke multiplicity, y the antipodal multiplicity, and x_j the remaining a−1 chord multiplicities, with X=Σx_j. Then q=2z+y+2X. The rim degree is q−z and the hub degree 2az. The hub–rim cut is q+(2a−3)z. The worst rim–rim cut is 2q−2z−2M, where M=max(y,x_1,…,x_{a−1}).

At fixed z, the least possible M is ceil((q−2z)/(2a−1)). To see sufficiency, write T=q−2z. We need 0≤y≤M with parity T, and T−y between 0 and 2(a−1)M. The possible total capacity is (2a−1)M, dropping by just one if M has the wrong parity. In that case T could not have equaled the original capacity anyway. Any leftover even amount is filled by the a−1 chord counts bounded by M.

The best rim–rim value is nonincreasing in z: one more spoke takes away two budget units and can lower M by at most one. The hub–rim value is increasing. Take z=h or h+1. At z=h the gain over (4a−2)h is zero for r=0,1 and is r for r≥2. Any z<h cannot improve this by the hub bound (also at r=1). At z=h+1 the rim gain is zero or less for r≤1, is two for r=2, and equals 2r−4 for r≥3; for r≥2 that is no larger than the hub gain. Any z>h+1 cannot improve it by the rim bound. This proves the formula, including the cases where z=h+1 is not feasible and can be dropped.

The distinction from [the dyadic seam's top bit](./weil-project-zeros-dyadic-seam-character-splitting.md) is exact: here the same antipodal orbit controls the allowed **budget increments**, while the invariant linear reading additionally requires a group character and its stabilizer conditions. These are statements about separate models on a shared geometry.
