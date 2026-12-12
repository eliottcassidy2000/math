# A six-bit versus nine-bit seam: matrix multiplication, tournament tiles, and integral Frobenius comparison

**Scope.** This gives two tests for a proposed absolute-shtuka comparison, not the missing definition over Spec Z. The tests distinguish ordinary matrix multiplication from copying a complete metagraph tiling, and simultaneous changes of a shared mark from independent averaging.

## 1. Which tensor is encoded by the paired tilings?

Follow the [exact marked matrix–tiling dictionary](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/matrix_tiling_trijection_five_states_20261205/README.md). On a fixed forward path 0→1→2→3→4, the six free chord orientations give m=2^6=64 framed tilings. A binary 4×4 matrix is two such tiles (the independent strict upper and lower triangles) plus four diagonal bits. The tiles are coordinate charts with a shared ordered path. They are not new vector-space legs, and the one-hot address product testing equality of tile labels is not the matrix product.

For an ordinary product, preserve the middle index j, not the whole tile label. Over any field the trilinear tensor of tr(XYZ) has structure constants given by
```
MM_d = Σ_(i,j,k) e_(i,j) ⊗ e_(j,k) ⊗ e_(k,i).
```
Thus, up to grouping coordinates at each of the three parties, it is the product of three independent d-symbol pair wires. Here d=4; the integral 0–1 structure tensor reduces to the desired binary multiplication tensor mod 2. We do not take a Euclidean norm on F₂.

By contrast a common full tiling label at three sites is
```
Copy_m = Σ_(t in T) e_t⊗e_t⊗e_t,   m=|T|=64.
```
The distinction is already visible without an asymptotic-spectrum theorem: across any one-party cut, MM_d has rank d² (its d² rows have disjoint nonempty support) and Copy_m has rank m. Local linear maps cannot increase that rank. Over R or C, the cut flattening of Copy_m^⊗r has m^r nonzero singular values, all equal to one. A sum of K local-map images of MM_4^⊗r has cut rank at most K·16^r, so its relative Frobenius error is at least
```
sqrt(max(0,1−K/4^r)).
```
In particular subexponentially many such charts do not even give a good Euclidean approximation. A fixed error δ<1 requires K≥(1−δ²)4^r. This is a lower bound, not a claim that the local-map cover achieving it exists.

## 2. What the public tensor methods transfer

The [Euclidean tensor paper](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Euclidean-geometry-in-the-asymptotic-spectrum-of-tensors-November-24-2026/paper.pdf) prices a pair wire by distance times log₂ alphabet size and a shared planar index by half the convex-hull perimeter times that log. Put the three parties at corners of a unit equilateral triangle. The marked MM₄ register then has three pair wires and cost 3 log₂4=6, while a genuinely three-way shared 64-tiling label has cost (3/2)log₂64=9. No claim about the value of the matrix multiplication exponent is needed here.

The [arithmetic tensor paper, “Modular approximation of shared labels”](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex) treats a decomposition Y=Z+L+G: L has small relative Frobenius norm, and G has integer entries divisible by 2^Q. The fractional precision of dyadic Z costs a separate ratio B/(B+Q). Its proof compares spectral values after amplifying compatible local tests and keeps both error channels instead of replacing one by the other. In its stated high-precision/subexponential regime (relative Euclidean error o(1), B=o(Q)), replacing the full tiling label by ordinary MM₄ wires still costs 9r−o(r) in some summand, not 6r. This is an application of the public paper's stated setting, not an independent verification of its general theorem. The cut-rank bound above is unconditional and does not allow the extra modular summand.

The companion [Adelic comparison manuscript](https://github.com/openai/math/blob/0a7d702ba75db81ba09de7600adeefcd637588c1/preprints/Adelic-comparison-for-tensors-and-Hodge-filtrations-December-11-2026/build/main.tex), §§A3–A10, supplies a more precise model for the next arithmetic step: choose bounded-block tests, lift them and take a field trace with precision chosen beforehand, then bound a weighted sum of local comparison gaps by the height. It does not identify an absolute arithmetic base or turn a binary chart into an arithmetic Frobenius. Here the two norms and a jointly chosen set of tests are actual requirements, not analogies based on 64.

## 3. Exact dyadic cost of erasing marks coherently or separately

In this specific framed chart the free flips form G=F₂^6, acting regularly on the 64 tilings. This is the flip action on the chosen chart, not the claim that all unlabelled tournaments admit this group of automorphisms. Over R=Z₂ take the permutation lattice L=R[G]. For any permutation orbit O of size m, its invariant generator u_O=Σ_(x∈O)e_x maps to m times the generator of coinvariants. In the bases indexed by the orbits, the natural map L^G→L_G is diagonal with these orbit sizes. The unique equivariant averaging *projection* over Q₂ is the rational uniform average on each orbit (uniqueness follows since source and target trivial multiplicity spaces are linked by the invertible invariants-to-coinvariants map over Q₂). In particular there is no G-equivariant integral splitting on an orbit of even size.

On L^⊗r compare two actual models:
```
independent flip at each occurrence   one orbit of size 64^r;
one shared flip at all occurrences   64^(r−1) orbits of size 64.
```
Thus the invariant-to-coinvariant maps have respectively one dyadic Smith depth 6r, and 64^(r−1) equal depths 6. For the diagonal action this can be seen in an explicitly integral marking: (x₁,…,x_r) ↦ (x₁,x₂−x₁,…,x_r−x₁). Frobenius charts with a shared translation act only on the first slot; all relative marks are retained. Iterating independent averaging is not the same as changing one common trivialization.

There is a plain two-norm witness for the cost. The rational projector has all nonzero entries 2^(−k), with k=6r (independent) or k=6 (diagonal); let s be a competing dyadic denominator exponent. If s<k, the nearest element of 2^(−s)Z to any nonzero entry differs by at least 2^(−k). Adding any integral 2^Q error cannot change that lattice. Therefore the residual real Frobenius norm is at least the Frobenius norm of the projector itself. The first fractional precision that allows relative error <1 is exactly k. At that precision the projector is exact. This is an elementary result for the displayed projector in its marked basis, not a lower bound on all adelic lattice bases or comparison constructions.

## 4. A typed next test for absolute shtuki

In a finite-place comparison model with an actual ring and pullback σ, retain the lattice, the marked middle register, and the comparison σ*E→E before composing. In matrices the rule is F σ(G); a common change of marking cancels on the middle register, and a separate change does not. A proposed descent by scalar averaging must explain the Smith defects above. Integral alternatives are to retain the shared marking or its relative-label lattice, and to carry the invariants-to-coinvariants map rather than divide it away. An adelic comparison must then supply actual gluing, uniform control of these integral defects, compatible archimedean norms, and an independently proved slope estimate. The finite calculations are compatible with this design test; they furnish neither the arithmetic base nor the Stepanov height inequality. Compare [Scholze's proposed suspension and multiplicative flow](https://people.mpim-bonn.mpg.de/scholze/Gestalten.pdf#page=85).
