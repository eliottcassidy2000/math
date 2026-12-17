# Three bounded ledger coefficients have sharp integer-weight constant 3

Refine the [bounded integral ledger packing](https://github.com/eliottcassidy2000/math/blob/2f0f85d55426f94fa71697f1ae1b611106226c53/research/erh-bounded-frobenius-ledger-optimal-integer-weight-packing.md). For three independent integer coordinates in [−B,B], let W(B) be the least possible largest positive integer weight in an injective scalar pack. The usual positional choice has largest weight (2B+1)². The sharp leading constant is instead **3**:
```
3B² + (11/3)B − O(1) ≤ W(B) ≤ 3B² + 4B + 1.
```
In particular W(B)/B² tends to 3. The bounds apply coordinatewise when each ledger coefficient lies in an integral basis box of the original character field. They do not identify which formal ledger vectors come from actual Hecke zeros.

## Explicit construction

Set m=B and use weights
```
(3m²+2m, 3m²+4m+1, 3m²+3m+1).
```
They are the cross product of v=(2m+1,−m,−m) and w=(m,m+1,−2m−1). Since the second and third weights differ by m and the third is 1 modulo m, their gcd is one; the primitive kernel lattice is exactly the integer span of v,w. To see primitivity directly, Bézout gives an integer vector pairing to 1 with v×w, so adjoining that vector gives determinant one.

If a relation kv+lw has maximum absolute coordinate at most 2m, subtract the third coordinate from the second to get |(3m+2)l|≤4m; hence |l|≤1. Subtract the second from the first to get |(3m+1)k−l|≤4m, hence |k|≤1. The nonzero cases, up to a common sign, are v,w,v+w,v−w; each has a coordinate of absolute value at least 2m+1. Thus no nonzero relation can be a difference of two input vectors.

## The missing lower-bound constant comes from a hexagon

Sort any successful weights as a≤b≤c. They must be distinct and can be taken primitive. Put D=2B+1. Project the integer kernel to its first two coordinates; it is the lattice Λ={(x,y) in Z² : ax+by≡0 mod c}, of covolume c. Injectivity implies that the interior of the region
```
|x|≤D, |y|≤D, |(a/c)x+(b/c)y|≤D
```
contains no nonzero lattice point, since the hidden third coordinate is integral. The planar area bound is four times the covolume: if the half-scaled region had area greater than c, two of its points would coincide modulo Λ, giving the forbidden nonzero difference. The region contains the hexagon |x|,|y|,|x+y|≤D of area 3D², hence c≥3D²/4.

There is a slight linear refinement. Write u=c−a, v=c−b. The nonzero kernel vector (v,−u,u−v) implies u≥D, and v≥1. If a+b≤c, the region is the whole square and c≥D², never optimal against the construction. Otherwise put s=(u+v)/c<1 and t=uv/c². The normalized area equals 4−(1−s)²/(1−s+t), at least 3+s because the resulting numerator difference is t(1−s)≥0. Thus
```
c ≥ (D²/4)(3+(D+1)/c).
```
Using the explicit upper bound on c for the optimum gives the asserted linear refinement. This is an exact area obstruction, not the weaker range-count bound.

## Reading and scope

For one integral basis coordinate with packed value z, choose an integer vector pairing to z with the weights using Bézout. The desired input, if it exists, is the unique vector in its translate of the kernel lattice inside the cube. Thus this is a decodable integer encoding, not just a dimension argument. At most the conjugate magnitudes of the weights need be updated in the previous norm-based precision bound. Raw Chebotarev class weights can include the individual centralizer normalizations as before; the optimized number here is the largest weight *after* that normalization. This does not yield a finite prime-sample estimator for the analytic coefficient.
