# Parity-only triangular arc test, with an exact two-letter defect bound

[Weil's convex-variable metric](https://github.com/eliottcassidy2000/math/blob/8542c27f8d7451664d9cdb0f88b504672712579b/research/weil-triangular-clock-exact-metric-one-variable-per-port-arc.md) compares each visited interval. Here is a simpler parity-only box test, together with the precise place where it can fail to be a true word test. It is exact for banks of at most three heights and for the full six-height bank except the one-letter hole. For four- and five-height banks its error in minimum translation cost is at most two, at the **same signed dihedral target**. It does not prove the period-three ball-count conjecture.

After fixing the dihedral sign of an a-letter to +1, the six triangular directions are
```
 (1,0), (0,−1), (−1,−1), (−1,0), (0,1), (1,1)
```
in cyclic height order. A negative-dihedral letter takes the negative direction. Let C be the convex hull of the available consecutive heights. For n letters with dihedral target d, put u=(n+d)/2 and v=(n−d)/2. These must be nonnegative integers. The **relaxed** translation test for target z is exactly
```
 z ∈ uC + v(−C).
```
The relaxation allows the origin as a triangular direction of either sign if it lies in C. No other new lattice directions are being added.

## Why there are no fractional splitting defects

We need an integral point of uC ∩ (z+vC). Both polygons in the intersection have the **same** orientation. Reorient the arc by an integral hexagonal rotation. For banks of three, four or six heights, the normal directions of C lie in a unimodular three-direction set (directly from the displayed vertices, or using the unimodular basis of the three-point triangle). An intersection of the homothetic translated copies therefore has integral vertices. A point or primitive segment, for banks of one or two heights, is immediate.

For the five-point bank with final vertex (0,1), the intersection has inequalities
```
 x≥l_x, y≥l_y, a≤x−y≤b, x+y≤s
```
with integer bounds. If a≤b, the first four inequalities have coordinatewise least point
```
 x=max(l_x,l_y+a),       y=max(l_y,l_x−b).
```
It satisfies all four and is integral. If the cap x+y≤s can hold at any point, it holds at that least point. Zero dilations are just point tests. This proves the integral splitting claim even though the five-point bank's two diagonal normals do **not** form a unimodular pair. Each lattice point in a dilated lattice polygon is a sum of the corresponding number of lattice points of the original polygon, by triangulating with all its lattice points into unimodular triangles. Since the displayed vertices and (when present) the origin exhaust the lattice points of C, this proves the relaxed criterion exactly.

## Removing the fake zero directions

For at most three consecutive heights the origin is absent, so the relaxed test is already exact. For four or more heights, eliminate any pair of fake zero steps at no added cost:
- with opposite dihedral signs, use any available vector and its negative on the opposite sign;
- with the same sign, use an antipodal pair, which all these banks contain.

There is at most one fake step left. With any three consecutive heights, two outer directions sum to the middle direction. Therefore replace a lone fake positive step by two positive outer steps and one **negative** middle step, or reverse all three signs for a fake negative step. The sum of triangular directions is zero and the net dihedral sign is unchanged. This adds exactly two letters. Every genuine a-count has parity d, so the relaxed and genuine minimum counts can differ only by zero or two on a fixed bank.

For the full six-height bank one can do better: if another genuine step exists, absorb a lone fake into it at no cost. With the same dihedral sign, split the other vector into its two neighbours. With opposite signs, write the other direction as a difference of two consecutive unit vectors (rotating the six-gon exhibits this for every direction), and put those two vectors on the appropriate opposite signs. Combined with the pair removal this leaves only the hole n=1, |d|=1,z=0; for odd n≥3 and all fake steps initially present, first replace a pair, then absorb the last zero into a genuine step. The hole needs exactly three letters in the full bank.

For testing a total word budget R, subtract the bank's walk price and take the largest remaining n of parity d. Shorter allocations can always be padded by a cancelling pair. Membership in uC+v(−C) is a fixed finite system of linear inequalities in z,u,v: its support constants add, and possible normals come from C and −C. Thus only the four- and five-height banks still need a genuine-word boundary correction when the relaxed count lies in the last two slots. This identifies a smaller counting obstruction than a general residue-class elimination, but the correction term and the full period-three cancellation remain open. The [odd-clock parity-price calculation](https://github.com/eliottcassidy2000/math/blob/80a099390dc6b80d4124db88f889ff33682acc94/research/lagrange-odd-companion-exact-hex-norm-ball-and-parity-price.md) likewise separates signed allocation from height traversal.
