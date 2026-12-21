# Exponent four: the ambient symmetry group fixes every gluing line

Use the [ambient normal form](gauss-hodge-wild-cubic-ambient-conductor-ring-normal-forms.md)
```
B=(Z/9)[t]/(t³+3,t⁵).
```
The subgroup V=3B is an F₃-plane with basis 3,3t. Every unital automorphism acts trivially on V. Thus there is no conjugacy between the two crossed embeddings, even if one forgets all of the higher-depth cubic coordinates. Their difference is exactly the slope of their single cubic gluing line in this pointwise-fixed plane.

Every uniformizer in B is uniquely εt+b t²+3c+3e t with ε=±1, and b,c,e mod 3. For an automorphism the cube condition forces ε=1, since all other terms in the cube vanish at depth five. Conversely every choice with ε=1 gives an automorphism: it obeys both relations and generates the whole ring by the filtration, inducing the identity on the residue field and a nonzero map on the uniformizer line. There are exactly 27 ambient automorphisms. Multiplying the new uniformizer by 3 gives 3t, so both basis vectors of V are fixed.

Write a wild Eisenstein equation π³+uπ²+vπ+w=0 with u=3a, w=3c₀. At different exponent four a and c₀ are nonzero mod 3 and v is divisible by 9. Normalize t=ε π with ε c₀=1 mod 3. Since τ=Tr/3 satisfies τ(t)=−εa, the image of the relative cubic ideal J=3 ker τ+9Z₃ in B is the line
```
L_λ = F₃ · 3(t+λ),    λ=εa ∈ {+1,−1}.
```
Hence both slopes are canonical under *all* ambient coordinate changes after normalization. The two rings with those marked lines have the same abstract crossed quotient; they differ as marked embeddings.

A cubic return reads that slope directly. In B one has (1+t)³=1+3(t−1), so its class dies in B^×/(1+L_λ) exactly for λ=−1. The principal relative quotient then has exponent 3; for λ=+1 it has exponent 9, as in the [local cyclicity test](shannon-hodge-wild-ternary-unit-quotient-cyclic-cubic.md). Equivalently the two coordinate lines are different already in V even though their unmarked dimensions and square-zero multiplication agree.

## Optional group structure

Write an automorphism as φ(b,c,e): t↦t+b t²+3c+3e t. The composition φ(b′,c′,e′) applied to the coefficients of φ(b,c,e) sends t to a uniformizer with parameters
```
(b+b′, c+c′−2bb′, e+e′+b(2c′−b′²)).
```
This follows from t³=−3, t⁴=−3t and 3t²=0. The group has exponent 3 (substituting the same triple three times gives zero), is nonabelian (take b=1 and c′=1 with the other inputs zero), and has center exactly the e-direction (commute with the b- and c-generators). In these parameters its two-step commutator pairing is the determinant pairing on the quotient by the center, up to the nonzero scalar 2. Thus the ambient automorphism group is the exponent-three Heisenberg group of order 27, whose entire action on the gluing plane is nevertheless trivial.

This is the finite spectral conductor ring and its marked embedding, not a statement about geometric cycles.
