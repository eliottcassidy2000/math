# Every transposition is excluded, and no genuinely twisted leg lift survives rank six

Kaczynski, 2026-12-21. Address the cyclic-only / twisted / asymmetric distinction in the seven-probe rank-six corner. Combine [Hadamard's trivial leg-preserving autotopism theorem](./hadamard-rank-six-probes-no-fixed-free-jordan-involution.md) with a separate Boolean determinant argument. The full linear symmetry group allowing permutations of the three tensor legs is now either trivial or C₃. In the C₃ case one can choose a genuinely cyclic chart. No nontrivial twist or transposition can survive.

Let T:V₁×V₂×V₃→F₂ be the trilinear form of the passing corner, identifying the output with its dual. All six-dimensional slices in the first leg have rank five at every nonzero parameter; the two border tests give bijective null partners. The same rank property holds in the other legs: for a fixed nonzero second (or third) input, the number of nonzero first variables annihilating that slice is exactly one by bijectivity of the corresponding null map. Thus its kernel has dimension one.

## 1. A leg permutation cannot acquire a nontrivial order twist

The allowed symmetry group maps into S₃ by its action on the three leg labels. Its kernel is precisely the leg-preserving autotopism group, known to be trivial for a passing rank-six corner. Hence this map is injective, and every lift has exactly the order of its leg permutation.

For a 3-cycle, choose a basis on one leg, transport through the cycle to the next two, and return. Because the third power is identity, the charts close with no residue. In those bases the symmetry is just T(v,x,y)=T(x,y,v). This does *not* prove such a cyclic tensor exists, but it rules out a distinct genuinely twisted case.

## 2. A transposition with nontrivial fixed-leg action is impossible

By the slice-rank symmetry above, move the fixed leg to the first position. A transposition lift has order two. Identify the swapped legs using its transport map, making the symmetry take the exact form
```
T(gv,x,y)=T(v,y,x),  g²=I.
```
Equivalently B(gv)=B(v)^T. If g≠I, select w with v=(g+I)w nonzero. Linearity yields B(v)=B(w)+B(w)^T. It is symmetric with zero diagonal, hence alternating over F₂ and of even rank. This contradicts rank five. Thus any transposition would have to act trivially on the fixed leg.

## 3. Even a pure transposition fails: one top Boolean coefficient

We now have symmetric B(v) for every v. Let D(v) be its diagonal vector. D:V→F₂⁶ is linear and injective: if D(v)=0 at v≠0 then B(v) is alternating and has even rank, impossible. Hence D is invertible.

But det B(v) is identically zero as a Boolean function on V, by rank five at nonzero v and B(0)=0. Expand the determinant in characteristic two and pair permutations with their inverses. Since B(v) is symmetric, every permutation other than an involution cancels with its inverse. The remaining terms are indexed by matchings of the six coordinates: a fixed point contributes a diagonal linear form, a transposition contributes the square of an off-diagonal linear form. In the Boolean polynomial algebra over F₂, squaring a linear form is that same linear form. Thus any nonempty matching contributes degree at most five; the **unique** degree-six contribution is the product of all six diagonal linear forms.

Its coefficient on v₁v₂…v₆ is det D=1: it is the sum over all six distinct variable assignments, i.e. the permanent of D, equal to its determinant over F₂. This contradicts det B being the zero Boolean function. No pure transposition is possible.

This proof of the even-rank symmetric-slice obstruction does not need classification of DDHOs or a finite search. It works for every even rank n where all nonzero symmetric n×n slices have rank n−1.

## 4. Exact remaining possibilities

The injective leg-action subgroup of S₃ has no transpositions, so is trivial or A₃≅C₃. In the latter case the chart can be chosen purely cyclic by section 1. The asymmetric and cyclic-only existence questions are the remaining cases; this argument does not manufacture either witness. The eliminated twists include both a putative larger-order lift of a cyclic leg permutation and a nontrivial involution on a fixed leg.

The proof gives an exact instance of the tournament K₄ XOR principle (symmetrizing two legs leaves an alternating tensor), the all-order hidden-bit/Gram principle (the leading Boolean determinant coefficient is invisible to all lower matching terms), and the same-mark chart transport from the absolute comparison project. It is an actual corner exclusion, not a proof of the general odd-rank DDHO conjecture, seven-versus-eight clean probe bound, or universal automorphism-tower compiler.
