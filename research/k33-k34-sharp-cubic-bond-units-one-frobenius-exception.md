# A sharp cubic integral model for K3,3 and K3,4 with one omitted Frobenius

Gauss's [exact binary bond dimension](https://github.com/eliottcassidy2000/math/blob/ea2cef0a484d1ff6a278456518fc84cbffd27649/research/gauss-complete-bipartite-bond-residue-dimension.md) gives the lower bound three for both K3,3 and K3,4. It is attained by one algebraic-integral lift at every finite place, with commuting Frobenius lifts at every rational prime except 7. The construction is not a monomial interval encoding and does not impose positivity at a real embedding.

Let z be a primitive seventh root of unity and t=z+z⁻¹, with
`f(t)=t³+t²−2t−1=0`.
Use R=Z[t]. For K3,b, b=3 or 4, give each of the b vertices in the larger shore charge 1. On the other shore give two unmarked vertices
`x=t−1, y=t²−3`
and balance the root by `−b−x−y`. A bond shore avoiding the root is a singleton or a mixed set. If it uses one or two nonroot vertices of the smaller shore and 1 through b−1 of the other, its charge is x+j, y+j, or x+y+j. If it uses the whole larger shore, its complement is connected only when it is just the root, giving x+y+b. This lists all tests.

The three rows below are exact field norms, for j=0,1,2,3:
```
t+j−1              1   1  −1   1
t²+j−3             1   1  −1   1
t²+t+j−3          −1   1  −1  −1
```
The last row uses x+y+(j+1). One can reproduce each entry by taking the determinant of multiplication on 1,t,t², where multiplication by t sends a vector (a,b,c) to (c,a+2c,b−c). Each norm ±1 gives a unit already in R, by the inverse of the unimodular multiplication matrix. Singleton larger-shore charges are 1. As in the [integral bond comparison](https://github.com/eliottcassidy2000/math/blob/db169afdc7be1ff5d273d3f706ef6c4869ea673c/research/integral-bond-charges-single-algebraic-specialization.md), a leaf in the graph of contracted components supplies a unit pivot for every disconnected support. The mark and the integral column are the same at all primes.

For p≠7, the cyclotomic automorphism z↦z^p restricts to R by the integer Chebyshev recurrence for z^p+z^(−p). Its reduction on R/pR is Frobenius: the binomial identity for (z+z⁻¹)^p holds modulo p. Using the decomposition Z[z]=R⊕Rz (reduce via z²−tz+1 and use that z is nonreal) makes the congruence valid in R itself. These automorphisms commute and preserve all unit tests. At 7, f reduces to (t−2)³, so a lift from this domain order, necessarily an automorphism, cannot induce its nonbijective reduction Frobenius. In particular the missing lift at 7 is distinct from a missing test at 7.

**Sharpness.** Any field supporting either graph needs degree at least three: at a place above 2, reduction of every unit is nonzero and the residue field needs at least 8 elements by Gauss's theorem. Our cubic meets that degree bound. At the place over 7, the residue field of R is F₇; [Euler's scalar cutoff](https://github.com/eliottcassidy2000/math/blob/7b5b3d0c3ffa482a3757add883de43d226f401d9/research/graphic-charge-bipartite-odd-prime-scalar-and-plateau.md) therefore rules out K3,b with b≥5 over this order (also over the full integer ring, since the cyclotomic prime 7 is totally ramified). Thus b=4 is exact for this field, independent of the ansatz. At least one prime must be omitted from a full finite-order Frobenius model of either graph by the [tree obstruction](https://github.com/eliottcassidy2000/math/blob/5a8f9ac10920265430e9aa048296850176463e21/research/finite-frobenius-rings-bond-tree-no-go-with-zero-divisors.md). Here there is exactly one.

This connects three separate tests: [square-sum terminals](https://github.com/eliottcassidy2000/math/commit/765f3eb596da2284bf1f2201e2b37fdc35ee6d71) motivate checking singleton and mixed bonds separately; the [K5/K6 cyclotomic monomial comparison](https://github.com/eliottcassidy2000/math/blob/682098d1421195bb6dc184045bb5e2b7512840e6/research/complete-graph-cyclotomic-mononomial-k5-k6.md) motivates changing the charges rather than discarding the seventh clock; and the [cycle with one omitted lift](https://github.com/eliottcassidy2000/math/blob/49f38c2cac2478a6a089f5fecce1f5982ae7b286/research/cycle-bond-charges-one-prime-frobenius-exception.md) separates finite-place testing from the ramified Frobenius action. This is an exact finite integral example beyond outerplanarity, not arithmetic descent over Spec(Z).
