# Nonlinear seam sections at prime powers

The [odd-field elementwise test](https://github.com/eliottcassidy2000/math/blob/5262ab2d3550a2e69241eea96c44f6f250f70c93/research/project-zeros-seam-elementwise-nonlinear-odd-splitting.md) and [marked binary nonlinear test](https://github.com/eliottcassidy2000/math/blob/d7fe8388c28f680736369147a9cd060457ea1046/research/project-zeros-dyadic-seam-cyclic-nonlinear-splitting-criterion.md) have a common extension. Use the integral incidence lattice reduced modulo p^k, and assume p^k divides n−1 for odd p, or 2^(k+1) divides n−1 for p=2. Write W for the lattice reduction and J for the all-ones residue.

For odd p or k≥2, the set map W → W/RJ admits an equivariant section under a relabeling group H **if and only if every p-element of H fixes an unordered edge**. At odd p this means a pointwise fixed pair. At 2 the edge may have swapped endpoints. In the binary exception k=1 an additional sum-of-orbits condition is needed.

## Mechanism

Any stabilizer of a quotient point acts by translations on its fiber, since J is invariant. An equivariant section exists iff no g and x have (g−1)x=cJ for any nonzero c. It suffices to test p-elements: a suitable power prime to p kills the prime-to-p part of a hypothetical g while multiplying c by a unit. A fixed edge forbids the translation by evaluating that coordinate.

Suppose a p-element has no fixed edge. It fixes precisely one vertex z, by n≡1 mod p and the lack of a fixed pair. In the integral elimination chart at z, W is zero-total on interior edges, and J is the constant ones vector. All interior orbits have size divisible by p. Put c=p^(k−1). On each interior orbit of length ℓ, first assign an arithmetic progression of step c (sign according to action convention); the wrap is valid since ℓc=0. Its sum, up to sign, is c ℓ(ℓ−1)/2. At odd p this vanishes modulo p^k. At 2, if the shortest orbit has length 2 and k≥2, the total is even, and changing the base of any length-two orbit changes the total by an arbitrary even residue. If all the orbits have length at least four, every individual sum already vanishes. Thus the translation can be built inside the zero-total module.

For k=1 at p=2, the same progression has parity one precisely on the orbits of size two; changing orbit bases cannot change parity when all lengths are even. Thus a binary translation exists exactly if the element has no fixed edge and an even number of size-two interior orbits. This recovers the cycle description of the binary test in the marked model.

## The new comparison on nine vertices

Take one fixed vertex and regular binary translations F₂³ on the other eight. Every nonidentity element is an involution, and fixes every edge connecting a point with its translate. So the nonlinear equivariant section exists at modulus four, **even though every linear invariant reading of J is zero** by the [dyadic reading ideal](https://github.com/eliottcassidy2000/math/blob/a8c8bd1eda427fd7b404527a8b33aafa55ef5118/research/hardy-project-zeros-dyadic-seam-exact-reading-ideal.md). In contrast the regular C8 rotation has an invariant linear read of value 2 but no nonlinear equivariant section at the same precision. Thus positive linear visibility and existence of a nonlinear section are incomparable. The result is a finite choice-of-representative theorem, not positive gluing or absolute descent.
