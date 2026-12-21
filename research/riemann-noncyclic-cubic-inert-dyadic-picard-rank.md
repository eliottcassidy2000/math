# Inert dyadic Picard kernels without cyclic Galois symmetry

The [cyclic one-unit formula](https://github.com/eliottcassidy2000/math/blob/c6afe6153fde269481f9221032aa226174b9a4c1/research/riemann-cyclic-cubic-inert-dyadic-picard-one-unit.md) depends on the *global* availability of the local Frobenius conjugate. For a general cubic field inert at 2, the norm-one local lattice still has rank two, but the global projection is a plain Z2 submodule. In particular it can have rank one and leave a second growing cyclic factor, even if one unit is primitive at the first local layer.

Let T = ker Tr in the integers of the inert completion. For every global norm-one unit epsilon, put the vector log(epsilon^7)/14 in T. The denominator is legitimate because log of a depth-one principal unit in this unramified norm-one group is in 2T. Let L be the Z2-span of the vectors, with elementary divisor exponents h1,h2 in the ambient T, assigning infinity to a missing rank. Put eta=1 if all global units reduce to 1 in F8× and eta=0 otherwise. Then the dyadic factor of the crossed Picard kernel at precision 2^e is
```
C7^eta × C_(2^min(e−1,h1)) × C_(2^min(e−1,h2)) × C_(2^max(0,e−2)).
```
This factor splits independently of the odd places by the same unglued singleton adjustment as before. It is a Picard-kernel computation, not a claim about maximal-order ideal classes or geometric cycles.

The proof is the local square/log identification with T from the cyclic-case note; its local argument needs only inertia, not that Frobenius globalizes. The normalized principal component of a norm-one unit is read by log(epsilon^7)/14, which is the same as half its principal logarithm. Reducing the local module at precision 2^e gives T/2^(e−1)T, and elementary divisors compute the quotient by L. Separately sign gives exactly the rational sign, and the 7-primary images are independent by taking powers in each finite group.

## Two noncyclic examples checked just modulo four

* **x³−x−1.** This field has signature (1,1), so norm-one global units have rank one. The root theta has norm one, nontrivial residue mod 2, and theta^7=1+2theta+2theta². Thus its local vector is primitive, regardless of whether it is chosen as the global generator. It follows that eta=0 and (h1,h2)=(0,infinity). The kernel factor is C_(2^(e−1)) × C_(2^max(0,e−2)), of order eight already at e=3.
* **x³−5x+1.** This field is totally real and noncyclic (discriminant 473). The units −theta and theta−2 both have norm one; their seventh powers mod 4 are 1+2theta+2theta² and 1+2theta, respectively. Their leading vectors theta+theta² and theta are independent on the trace-zero plane, hence the two local logarithms span T. The residue is nontrivial, so eta=0 and (h1,h2)=(0,0); only the rational norm factor survives.

Both polynomials are irreducible mod 2, so theta gives the maximal-order completion basis at 2 and the mod-four reductions suffice. No claim of a global integral basis or prescribed fundamental units is needed.
