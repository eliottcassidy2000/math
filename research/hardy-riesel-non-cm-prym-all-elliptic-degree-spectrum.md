# The non-CM triangular Prym has an exact all-degree elliptic spectrum

Extend [Euler's low-degree Prym census](https://github.com/eliottcassidy2000/math/blob/3351864fa08c1463c5925cbb2dfc37e5b9595b47/research/euler-riesel-prym-intrinsic-axes-and-degree-five.md) for a complex elliptic curve E with End(E)=Z, including [Cauchy's explicit non-CM signed model](https://github.com/eliottcassidy2000/math/blob/5363fbc72c1d0c29dcf276528a20e55516157c96/research/cauchy-riesel-free-signed-ordered-root-model.md). Give E² the A₂ polarization [[2,−1],[−1,2]]. The result counts embedded elliptic subgroups through the origin, not translates or isogeny types.

Every elliptic subgroup is the image x↦([a]x,[b]x) for a primitive integer pair, unique up to common sign. Indeed one nonzero projection f from the subgroup to E is an isogeny. Composing the inclusion with its dual f̂ gives two endomorphisms of E, hence an integral pair. Divide by the common gcd without changing the image; primitivity gives an injective map by Bézout. Equality of images now forces the primitive maps to differ by a unit of End(E), namely ±1.

By Euler’s three-map degree identity the restricted line-bundle degree is a²+b²+(a−b)²=2(a²−ab+b²). Thus odd degrees never occur. At degree 2n the subgroup count is zero unless
```
n = 3^e · ∏_{p≡1 mod 3} p^e_p,       e∈{0,1}.
```
For such n it is exactly **3·2^ω**, where ω counts the distinct split rational primes p≡1 mod 3 dividing n. In particular the first degrees and counts are (2,3), (6,3), (14,6), (26,6), (38,6), (42,6).

## Eisenstein factorization and the retained orientation

In the Euclidean ring Z[ω₃], ω₃²+ω₃+1=0, the norm of a+bω₃ is n. A prime inert in this ring would divide both a and b; a squared factor above the ramified prime 3 has the same effect. At a split prime p, using both conjugate prime factors would again divide both coordinates by p. Hence each distinct split prime power goes wholly into one of its two conjugate factors, independently. Conversely these conditions imply primitivity. There are six Eisenstein units and we identify only common sign, giving the factor 3.

On directions modulo common sign, the marked cyclic deck rotation acts by the three units modulo sign. Its orbits are precisely the 2^ω choices of which conjugate factor to use. A reflection exchanges all those choices at once, so the unoriented polarized surface has 2^(ω−1) orbits if ω>0 and one if ω=0. The latter is exactly n=1 or 3. Thus orienting the triangle of reflection axes separates each conjugate pair of direction orbits starting at degree 14, even though the polarization alone does not select a cyclic direction. This is a literal triangular-lattice dictionary, not an identification with an arbitrary tournament tiling.

The cumulative number through line-bundle degree D is (√3/π)D+O(√D log D): the ellipse for the quadratic form has area πD/√3, the primitive-point density is 1/ζ(2), and common sign divides by two. For the error, count lattice points in each dilated ellipse with boundary error O(√D/m+1) and apply Möbius inversion over m≤O(√D). A direct primitive integer-pair census checked all 2,400 values of n through degree 4,800. These assertions concern the given non-CM polarization, not a Riesel solution or a statement about arithmetic rank.
