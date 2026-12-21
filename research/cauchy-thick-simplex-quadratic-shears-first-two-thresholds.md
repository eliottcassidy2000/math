# The first two quadratic top-shear thresholds in every dimension

Extend [Euler's one-variable shear census](https://github.com/eliottcassidy2000/math/blob/b9bca8e1356382b05d4d1e7e7f36e2e7c971bec7/research/euler-thick-affine-top-layer-quadratic-shear-count.md) to the [multivariable thick simplex](https://github.com/eliottcassidy2000/math/blob/4f0427e59c5ff450b60071b99ab3814b54153520/research/euclid-thick-affine-simplex-complete-through-p.md). Let p≥5, d≥1, t≥3, R=Z[y_1,...,y_d]/(p,y_1,...,y_d)^(t+1), H=R^×⋊Aut_ring(R). A quadratic top shear adds to an element a linear function S of its degree-two y coefficients modulo p, taking values in the top homogeneous slice. Exactly the following dimensions occur up to the second threshold:
```
0  for 3 ≤ t < 2p,
1  for 2p ≤ t < p(p+1),
2  for t = p(p+1).
```
These are dimensions of the specified top-layer shear subgroup, not of the whole next automorphism group.

## Exact equivariance criterion

Put V=F_p^d in the linear variables, U=p and Y_i=y_i in the graded slice. The quadratic coefficient space is Sym²(V). Let g=I+Sπ₂. It fixes 1 and all y_i. It normalizes H iff
```
S ∈ Hom_AGL(V)(Sym²(V), F_p[U,Y_1,...,Y_d]_t),
```
where on the target the affine group acts by Y↦AY+cU, and on the source it acts by the symmetric square of A (translations trivial).

Necessity: a pure affine substitution has no quadratic coefficients in the images of 1 and y_i. Its conjugate by g fixes 1 and agrees on the y_i with the original substitution; membership in H consequently makes it the original substitution. Comparing on quadratic monomials yields the stated equivariance.

For sufficiency first conjugate multiplication by a unit. Modulo p, the degree-two output is the scalar multiple of the input quadratic part plus terms from its constant and linear parts. On the top layer the unit acts only by its scalar residue, so the quadratic terms cancel in the commutator. The remaining constant term is a top-layer multiplier correction (rescale by the unit residue), and the linear terms can be absorbed by substitutions of y_i by y_i plus a top-layer vector, independently for every i. For an arbitrary ring substitution, modulo p only its linear part enters the transformation of the quadratic input, and equivariance cancels precisely that contribution against its action on the top layer. The remaining terms arise from its quadratic coefficients on linear input; they too are absorbed by top-layer corrections to the y_i, using the inverse linear part if composing on the output side. There are no constant terms for a ring substitution. These corrections act through the constant and linear input modulo p because multiplication of a top-layer term by the maximal ideal is zero. They are legitimate units and substitutions, and replacing S by −S proves equality of the conjugated subgroup. Also g meets H only at the identity since it fixes 1 and y_i. Composition adds S since the top layer is in the kernel of π₂. Faithful affine conjugation therefore supplies this elementary abelian subgroup in Out of the second affine group.

## Translation invariant ring and first thresholds

Set W_i=Y_i^p−U^(p−1)Y_i. Translation invariants are F_p[U,W_1,...,W_d]: divide successively by the monic polynomials Y_i^p−U^(p−1)Y_i and consider the degree-<p remainder in each variable over the fraction field with U and the W_i fixed. Invariance under the p distinct translations forces that remainder constant in the chosen variable. The W_i transform under GL_d(F_p) as a copy of V. Thus the Hom space splits by W-degree k into
```
U^(t−pk) Hom_GL(V)(Sym² V, Sym^k V)
```
over 0≤k≤t/p, and scalar matrices force k≡2 mod (p−1).

At k=2 the only equivariant maps are scalar: the diagonal torus forces the image of Y_i² into its own one-dimensional weight, coordinate permutations make all such coefficients equal, and squares of linear forms span the quadratic space for odd p. This gives the shear q(Y)↦U^(t−2p)q(W). The next possible degree is k=p+1. At that degree the torus forces the image of Y_i² to be a combination of W_i^(p+1) and W_i² W_j^(p−1) for j≠i. A transvection on W_j by W_i fixes the source Y_i² and isolates the nonzero coefficient p−1 of W_i³W_j^(p−2); all cross terms vanish. Again the remaining coefficient is common to every i and the squares span. Attainment is by the polarized Frobenius map, sending Y_iY_j to (W_i^p W_j + W_i W_j^p)/2. This is equivariant because matrix entries are in F_p. Hence that new space is also precisely one-dimensional, giving the second threshold.

Archive transfers: the [single-variable carry count](https://github.com/eliottcassidy2000/math/blob/b9bca8e1356382b05d4d1e7e7f36e2e7c971bec7/research/euler-thick-affine-top-layer-quadratic-shear-count.md) supplies the graded invariant; [Littlewood's independent monomial scalings](https://github.com/eliottcassidy2000/math/blob/48156ebc84b531c1061e6d4b61ad591d0b3a2628/research/littlewood-thick-affine-monomial-simplex-complete.md) give separate torus marks; [Euclid's first collision](https://github.com/eliottcassidy2000/math/blob/4f0427e59c5ff450b60071b99ab3814b54153520/research/euclid-thick-affine-simplex-complete-through-p.md) shows why a carry must act on the unresolved torus weights. Adding coordinates changes neither of these first two dimensions; any additional jump mechanism must lie outside this measured subgroup or beyond these thresholds.
