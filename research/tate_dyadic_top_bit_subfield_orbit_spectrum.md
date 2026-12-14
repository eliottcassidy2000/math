# The dyadic top-bit fibers are classified by subfields

The [finite irreducible-anchor comparison](https://github.com/eliottcassidy2000/abstract-structures/commit/d5c88e8d8ed3c04eb34b4099f6a8f69583d27a92) leaves, at \(2^j\) with \(j\ge2\), one common commutator error in the top bit of each symmetric coordinate. The [sharp third shift](https://github.com/eliottcassidy2000/math/commit/91aaab2ca8274e87ae9d42b7cc481a25c5f3c9dc) removes it. The sizes before that repair have a complete subfield spectrum.

Let the rank be \(g\) and the number of separately observable symmetric coordinate matrices be \(t\ge1\), with reductions \(\bar Q_1,\ldots,\bar Q_t\). With two linked anchors \(I,D\), set \(F=\mathbb F_2[\bar D]\cong\mathbb F_{2^g}\). In the normalized toric coordinates, possible changes to the top-bit tuple are the image of
\[
      F\longrightarrow (\operatorname{Sym}_g\mathbb F_2)^t,\qquad
      b\longmapsto ([b,\bar Q_1],\ldots,[b,\bar Q_t]).
\]
Its kernel is the intersection with \(F\) of the common commutant. This intersection is a subfield: it contains \(1\), is closed under sums and products, and the inverse of a commuting invertible operator also commutes. Write it as \(\mathbb F_{2^d}\), \(d\mid g\). The number of indistinguishable top-bit tuples is **exactly \(2^{g-d}\)**, including the original tuple. It need not be a power indexed by arbitrary \(d\); for example at rank four it can be 1, 4, or 8, but not 2.

## Exact counts by subfield

For \(e\mid g\), let \(E=\mathbb F_{2^e}\subset F\). We count reductions that stabilize at least \(E\). Each coordinate must be an \(E\)-linear self-adjoint endomorphism of \(F\) as a vector space of dimension \(g/e\) over \(E\). To see the correct adjoint, the original symmetric form in the irreducible-anchor field realization has the form \(\operatorname{Tr}_{F/\mathbb F_2}(cxy)\): self-adjointness of the full multiplication algebra lets one put all multiplicative factors in the second slot, and the trace pairing represents the resulting linear functional. For an \(E\)-linear map, self-adjointness for the original form is equivalent to self-adjointness for \(\operatorname{Tr}_{F/E}(cxy)\), by testing the adjoint identity after multiplying one input by arbitrary elements of \(E\) and using nondegeneracy of the trace on \(E\). This relative form is nondegenerate. Multiplication by its Gram matrix identifies its self-adjoint operators with all symmetric \((g/e)\)-by-\((g/e)\) matrices over \(E\), even in characteristic two.

Therefore the total number stabilizing at least \(E\) is
\[
 C(e)=2^{\,t g(g/e+1)/2}.
\]
By Möbius inversion on the divisor lattice, the number of reduction tuples giving fiber size \(2^{g-d}\) is
\[
             \sum_{d\mid e\mid g}\mu(e/d)\,C(e).
\]
This counts coordinate reductions, not already-quotiented orbits. Each fixed lower-bit tuple has the affine ambiguity already described. In rank four for one coordinate the respective counts are 16 with fiber size 1, 48 with fiber size 4, and 960 with fiber size 8. A direct check of all 1,024 symmetric binary matrices used an irreducible symmetric anchor with binary row masks \((11,5,2,1)\), testing all 16 elements of its multiplication field.

**An exact rank-one diagnostic.** If even one reduced coordinate is nonzero rank one, its image line must be preserved by any element of the stabilizer. For a field acting by multiplication, preserving a binary line forces a scalar. The ambiguity is then maximal, of size \(2^{g-1}\). This is the same reason a rank-one third *anchor* is maximally effective: demanding zero commutator with it kills all nonscalar freedom. Rank-one has opposite effects depending on whether it is an unknown coordinate or an imposed calibration.
