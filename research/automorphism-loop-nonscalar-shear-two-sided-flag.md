# The noncommuting upper-center test is a two-sided filtration test

The [exact shear upper center](https://github.com/eliottcassidy2000/math/blob/1121ebee351a50a4db09cf9ff02383faafbf9e8f/research/automorphism-loop-nonscalar-shear-central-series.md) is recursive, and [a generator audit](https://github.com/eliottcassidy2000/math/blob/27c00630d582270cdad25863550f977887f549e6/research/euler-twisted-kernel-upper-center-finite-generator-audit.md) avoids enumerating commutator words. There is also a nonrecursive matrix criterion: compare **both** the lower and upper filtrations on the shear module. It works for any finite abelian marked module H.

For T=H⋊A let I be the augmentation ideal acting on H and H_s={h:I^s h=0}. Then
```
Z_j(T) = H_j ⋊ C_j,
C_j = { a∈Z_j(A) :
         (ρ(a)−1)(I^r H) ⊆ H_(j−1−r) for every r=0,…,j−1 }   (j≥1).
```
Thus after computing the two module flags, every complement test is a set of linear restrictions on the matrix ρ(a)−1. No dynamic branch through A/C_(j−1) is needed for the additional module condition.

## Two-sided proof

For an additive endomorphism X of H put
```
F_j = { X : I^s X I^(j−1−s) H=0 for s=0,…,j−1 }.
```
This set is stable under multiplication on either side by action matrices ρ(b) and their inverses, since I^s is a two-sided ideal of the group ring. The key identity for j≥2 is
```
X∈F_j  iff  I^(j−1)X H=0 and [X,ρ(b)−1]∈F_(j−1) for every b∈A,
```
where the bracket on endomorphisms is the additive commutator. In one direction expand that commutator into the two terms, both in the indicated vanishing conditions. Conversely start at s=j−1, and descend. To move one augmentation factor Y=ρ(b)−1 from the right of X to the left write XY=YX+[X,Y]. With s augmentation factors on the left and j−2−s on the remaining right, the first term is zero by the condition at s+1 and the second by the commutator condition. Such Y span I additively, so every required expression vanishes.

Now the multiplicative commutator of a,b satisfies
```
ρ([a,b])−1 = ρ(a)⁻¹ρ(b)⁻¹ [ρ(a)−1,ρ(b)−1].
```
Its membership in F_(j−1) is equivalent to that of the linear commutator, by invariance under left multiplication by those units. Insert this in the earlier recursive formula for C_j and induct on j. The requirement [a,A]⊆Z_(j−1)(A) gives a∈Z_j(A); the remaining module requirements are exactly the two-sided identity. The base j=1 says ρ(a)=1. Replacing I^s-annihilation by H_s gives the displayed filtration form.

## A dual read and the earlier counterexample

If H is a finite-dimensional module over a field with a nondegenerate A-invariant pairing, H_s=(I^sH)^⊥: the adjoints of augmentation operators are again augmentation operators (send group elements to their inverses), so the two conditions are equivalent. The marked test is then
```
⟨ (ρ(a)−1)I^r H , I^(j−1−r)H ⟩ = 0    for every r.
```
One anti-diagonal of the paired flags determines the full module condition; using only one end can lose an obstruction.

For the natural UT₃ example, a=I+E₁₂ passes (ρ(a)−1)H⊆H₁ at j=2, but fails the second test (ρ(a)−1)IH=0: e₂ lies in IH and is sent to e₁. The two-sided formula sees this without evaluating any group commutator. In the scalar case the sides commute and every test reduces to the same scalar cutoff, recovering the old formula.

The result computes upper-center membership given marked matrices. It does not identify higher canonical kernels or establish the existence of an automorphism loop.

## Dimension of the allowed matrix space

For H of dimension m over a field, put d_r=dim I^rH and h_s=dim H_s. Then the ambient linear space F_j has dimension
```
∑_(r=0)^(j−2) (d_r−d_(r+1)) h_(j−1−r).
```
Choose a source basis adapted to the decreasing radical flag and a target basis adapted to the increasing annihilator flag. A source basis column in grade r can take precisely h_(j−1−r) free entries; columns in I^(j−1)H are forced zero. The flags are used independently as source and target bases, so no simultaneous diagonalizability or split A-module assumption is needed. This dimension describes the allowed ambient matrices X, not the number of group elements ρ(a)−1 that land in that space.
