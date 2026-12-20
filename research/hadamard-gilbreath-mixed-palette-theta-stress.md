# Mixed palettes can pass every cycle test and still be dependent

This sharpens the [single-port-cycle common quotient test](https://github.com/eliottcassidy2000/math/blob/83f9752e8791f99e34334c4260e46f0c1492ddb4/research/hadamard-gilbreath-palette-port-cycle-cumulants.md) and the [regular single-palette cycle-space test](https://github.com/eliottcassidy2000/math/blob/17e84c1ab298280f9a891f7b1451b4ecca6253e0/research/littlewood-gilbreath-holonomy-pairwise-independent-mask-circuits.md). In a mixed bank it is not enough to check every simple cycle, even if each palette has only two colors.

Let A be finite abelian, with independent uniform transport H_v in A at each port v. A port edge e=uv observes H_u-H_v modulo its palette kernel N_e; the palette count itself reaches its maximum exactly when this image is zero. The action-image tuple is uniform on the image of the linear map from A^V into Π_e A/N_e. By character duality, the annihilator of that image is the group of edge assignments λ_e in (A/N_e)^* satisfying signed sum λ_e=0 at each vertex, in A^*. Here each (A/N_e)^* is included in A^* via pullback, and sums use the orientation incidence signs. Thus:

- The full palette counts are independent iff this flow group is trivial. If nontrivial, the ratio of the all-maximal probability to the product prediction is exactly the order of the flow group.
- The first detectable dependence order is the smallest support of any nonzero such flow, because the same argument applies to every subbank.
- On a single cycle a flow is one constant character, up to the direction signs. This recovers the common quotient test, but at degree three or more a nonzero flow can split.

## First counterexample and unbounded separation

Take three length-two branches connecting s to t in the *port graph*. Let A=F₂² and teach each of the two edges of a branch the same one-bit character, respectively x, y, and x+y on the three branches. Use the regular action of the corresponding order-two quotient as its palette. Every simple cycle consists of two branches and its common character space is zero. Nevertheless at s and t the three distinct characters sum to zero. At an internal vertex the two incident characters must agree, so the sole nonzero flow uses all six edges. Every proper subbank is independent, but the all-maximal probability is 1/32 instead of 1/64. The six readings are uniform on their even-parity hyperplane.

More generally take r+1 length-two branches, r>=2, over A=F₂^r. Use r independent characters and their sum. Every simple cycle has length four and passes its individual independence test. The only nonzero flow uses all 2(r+1) edges. The gap between girth and the first dependence order is therefore unbounded. The same circuit works over F_p for any prime p with regular p-color quotient palettes, replacing even parity by the signed linear relation.

Ports themselves can be implemented as edge-disjoint paths with common endpoints in a tournament carrier, as in the preceding note. This is an exact finite model of the missing inter-mask relation, not a prime-adjacency bound.
