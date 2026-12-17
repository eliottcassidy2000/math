# An anisotropic integer pack has an exact rectangular regime

The [sharp equal-height three-coordinate pack](https://github.com/eliottcassidy2000/math/blob/d486d0a427ae1ee427ec91108293cbf244871214/research/ramanujan-three-bounded-ledger-integer-packing-exact-and-unique.md) uses a hexagonal kernel section. Unequal coefficient bounds have a rectangular regime with an exact answer and a full classification of optimal weights.

Let the three coefficient ranges be [−A,A], [−B,B], [−C,C] with positive integer bounds and **C≥A+B**. Require the largest weight w to be assigned to the C coordinate. Put A₀=2A+1 and B₀=2B+1. Then
```
min w = A₀ B₀.
```
All optima are described as follows (take the two other weights a,b in [1,w−1]):
```
gcd(a,w)=B₀ and gcd(b,B₀)=1,
or gcd(b,w)=A₀ and gcd(a,A₀)=1.
```
The note does not determine the unrestricted optimum when the largest weight may be assigned to either short coordinate, or the intermediate hexagonal regime C<A+B.

## Reduction to a finite cyclic tiling

If two short-coordinate pairs have the same weighted residue mod w, the implied difference in the long coordinate is an integer of absolute value at most 2A+2B≤2C, because both short weights are no larger than w. Those differences can all be realized in the original box, so a repeated residue is an actual collision. Conversely distinct short residues determine the two short coordinates; the original sum then determines the long coordinate. Hence injectivity is equivalent to A₀B₀ distinct residues, proving w≥A₀B₀. The mixed-radix weights (1,A₀,A₀B₀) attain this.

At equality, translate the short ranges to intervals starting at zero. Their modular progression sum tiles Z/w with each residue exactly once. At a primitive character ξ of that group the product of the two geometric sums is zero. Suppose the first vanishes. Then ξ^a≠1 and the order of ξ^a divides A₀. Its A₀ terms are distinct by injectivity, so that order is exactly A₀, which means gcd(a,w)=B₀. The first progression is the complete subgroup of size A₀, so the second must enumerate the quotient of size B₀; with B₀ consecutive multiples this says gcd(b,B₀)=1. The other vanishing factor gives the other case. The conditions are also sufficient, by the same subgroup/quotient read. This classifies all largest-weight optima under the marked assignment, without assuming positivity of any real or imaginary part of the decoded formal coefficients beyond the positive weights in the setup.

For A=B=1,C=2 the exact marked largest weight is 9. The two short weights need not be (1,3): (2,6) also works, since the first covers the quotient mod 3 and the second covers its subgroup. This is a finite additive readout result, not an assertion that an analytic Hecke ledger realizes the whole box.