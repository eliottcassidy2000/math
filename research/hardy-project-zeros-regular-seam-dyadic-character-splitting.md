# The dyadic regular-factor seam: an edge character at 2, a fixed edge at 4 and beyond

For n odd, use the integral lattice L of edge weights on K_n with unsigned incidence zero. Let a=2^k divide the reduced centering denominator's 2-primary part, or more generally assume 2a divides n−1. This assumption holds for the actual dyadic part of (n−1)/gcd(r,n−1) when an r-regular graph exists and n is odd, because r is even. The all-ones residue J belongs to L/aL: equivalently, with any vertex z marked the sum of all interior edge coordinates is binom(n−1,2), zero mod a. Using the integral lattice, not the enlarged binary incidence kernel, is essential.

Let H act by relabeling and let P be a Sylow 2-subgroup. It fixes a vertex z, since n is odd. The inclusion (Z/a)J in L/aL has an H-equivariant retraction if and only if one of the following holds:

1. P fixes an unordered edge **avoiding z**.
2. k=1, the number of size-two P-orbits of edges avoiding z is odd, and there is a nonzero character P → F₂ that vanishes on the stabilizers of every edge avoiding z.

The criterion is independent of the choice of P-fixed z because it tests the intrinsic retraction. Unlike at odd p, a fixed edge may have swapped endpoints. One must still keep the marked vertex out of the edge address.

## Proof

Over the integers, the interior coordinates identify L with the zero-total module: star coordinates are uniquely forced by the interior incident sums, and the incidence at z is minus twice the interior total. This is an integral module isomorphism, hence it remains an isomorphism after reduction even at 2. Work first with P; an invariant normalized functional can be transferred to H by the odd index [H:P], a unit.

Every functional on the zero-total module has the form edge pairing with weights c_e, unique modulo a global additive constant. P-invariance on the zero-total module says exactly that c_(ge)−c_e is independent of e, so it equals an additive character χ(g) in Z/a. Conversely a compatible character (vanishing on every edge stabilizer) gives such weights by choosing an arbitrary base weight on each orbit. Pairing with J sums the weights. A fixed interior edge gives a normalized functional directly.

Assume there is no fixed interior edge. Every orbit then has even size. If χ reduces to zero mod 2, every orbit weight is constant mod 2, and the pairing is even. If χ stays nonzero, it is surjective onto Z/a and the weights reduced mod 2 are equally split on each orbit. Their sum modulo 2 is the parity of the number of size-two orbits. But if k≥2 every orbit admitting this surjective character has size divisible by 2^k, since its stabilizer lies in the kernel. Thus the pairing is again even. When k=1, the two stated conditions are exactly enough to make the sum one. A retraction requires a unit pairing and any unit pairing can be normalized, proving both directions.

## Five-flag microcosm

With n=5 and z fixed, rotate the other four vertices cyclically. The two diagonals form one orbit of size two and the four sides one orbit of size four. The unique nonzero character of C4 sends its generator to 1 and vanishes on both edge stabilizers. Thus this C4 **does** split the binary seam without a fixed interior edge. Replacing it by the regular Klein four on the same four points gives three size-two edge orbits, but their stabilizers are the three different order-two subgroups. No single nonzero character kills all three; the seam does **not** split. A reflection of a square that fixes a diagonal setwise can split simply by sampling that diagonal. These are distinct from the [odd Sylow criterion](https://github.com/eliottcassidy2000/math/blob/277bafb76b8ead25864eec77c50890476ffca47f/research/hardy-project-zeros-regular-seam-sylow-splitting.md) and refine the [full-symmetry obstruction](https://github.com/eliottcassidy2000/math/blob/80e39c67d0125c0a7023897242f1325b35fe859b/research/project-zeros-regular-factor-seam-no-full-linear-symmetry.md). In the successful C4 example, a read is the sum of the coordinates of two opposite sides and one diagonal. This is a marked linear retraction, not a positive gluing or absolute-shtuka construction.
