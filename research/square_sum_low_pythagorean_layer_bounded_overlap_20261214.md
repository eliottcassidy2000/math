# Bounded multiplicity of the critical Pythagorean layer cover

The [pointwise low-tangent cover](https://github.com/eliottcassidy2000/math/blob/a59e6b6442f7c5b65e36be90d519d328ec00927f/research/square_sum_every_physical_edge_has_a_low_pythagorean_layer_20261214.md) has a uniform overlap bound. Fix a physical conflict with x,y>0, radius R=√(x²+y²), and z²=R²−2C. The number of primitive positive Pythagorean tangents (a,b,h) with h≤H and layer 1≤k=hz−ax−by≤Y is
```
≤ 1 + 4√(2H) √(Y/R+2CH/R²).
```
Consequently the cover at the critical thickness Y≍M/H has bounded multiplicity on any bulk radius comparable to M whenever 2CH<R. In particular summing the marked layer counts over such tangents gives a quantity comparable to the actual number of covered bulk edges, once the constant in the pointwise coverage theorem is satisfied. This does not convert an edge count into a matching count.

## The angle becomes a straight primitive strip

For a primitive tangent write
```
(a,b,h) = (m²−n², 2mn, m²+n²)/γ,
m>n>0, gcd(m,n)=1, γ∈{1,2}.
```
This represents both orientations; the tangent with odd first leg has opposite-parity m,n and the other orientation has both odd and γ=2. The primitive parameter pair is unique, from n/m=b/(h+a). Thus counting tangents counts distinct primitive integer vectors (m,n) of length at most √(2H).

Let θ be the physical angle of (x,y), θ₀ the tangent angle, and rotate parameter space by θ/2. The angles of (m,n) and the physical half-angle ray differ by (θ₀−θ)/2. The layer equation gives
```
Rh(1−cos(θ₀−θ)) = k+h(R−z) ≤ Y+2CH/R,
```
using R−z=2C/(R+z). The square of the transverse component of the primitive vector is
```
(m²+n²) sin²((θ₀−θ)/2)
   = γh(1−cos(θ₀−θ))/2 ≤ Y/R+2CH/R² .
```
All longitudinal components are nonnegative because both half-angles are in [0,π/4]. Thus the primitive vectors lie in one rotated rectangle [0,√(2H)]×[−W,W], W=√(Y/R+2CH/R²). No Farey independence assumption is involved; the varying angular thickness is exactly the constant width of this rectangle.

## Count by integer triangle areas

Sort the primitive vectors by slope. There is at most one on any ray from the origin, because all are primitive. Between consecutive vectors, the triangle formed with the origin has area at least 1/2, since the determinant is a nonzero integer. These triangles have disjoint interiors, are contained in the rectangle by convexity, and the rectangle has area 2W√(2H). If there are n vectors we have (n−1)/2≤2W√(2H). This gives the stated bound, including the degenerate case of a single vector.

At bulk scale R≥ε M and Y≤K M/H the term HY/R is bounded by K/ε. The condition 2CH<R also bounds CH²/R² (uniformly for fixed C). Combine with the pointwise low-tangent lemma, using a sufficiently large K and H≥4. Thus at critical thickness the tangent sum counts each edge at least once and at most a fixed number of times. Below the critical thickness the same overlap upper bound holds but coverage can fail. This separates the size of the cover from the multiplicity of its marked representations.
