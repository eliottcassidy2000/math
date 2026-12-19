# Arbitrary three zero reads are classified by a Frobenius relation

The [equal-step Smith test](https://github.com/eliottcassidy2000/math/blob/612cfc986d1bfe8d83b778ded3158da93e252a9d/research/chan-pak-cubic-clock-equal-step-smith-defect.md) rules out nontrivial equally spaced triples of zero reads in a full-projective cubic clock. For arbitrary gaps d,e, write z=θ^d and w=θ^e. Assume the cubic is irreducible mod p, d is nontrivial projectively, and the clock visits every projective point once. Then there is exactly one starting phase with zeros at all three offsets 0,d,e if
```
(w−w^p)/(z−z^p) belongs to F_p,
```
and none otherwise. For each fixed nonzero projective gap d, exactly p−1 other distinct, nonzero offsets work.

Indeed the forms ℓ, ℓ∘z, ℓ∘w are independent iff 1,z,w are linearly independent, because composing a nonzero read with multiplication by a nonzero field element cannot make it zero. The first two reads are independent. Their joint kernel is one projective point, which passes the third read iff w=a+bz. The Frobenius quotient tests exactly this relation: if the quotient is b in F_p, then w−bz is fixed by Frobenius and hence is in F_p. The allowed offsets give the projective line spanned by 1,z, which has p+1 points including 0 and d. In particular e=2d fails since 1,z,z² are independent.

For short projective orbits the same test still identifies the unique *candidate* starting point; it is a valid phase only if it lies in the marked orbit. This includes the [three-coset case](https://github.com/eliottcassidy2000/math/blob/b9d1e3f8feba48feed2981c658b37744f4332136/research/euler-chan-pak-tribonacci-projective-cubic-cosets.md). The test does not assume that an orbit with a scalar state multiplier visits a projective point more than once.

## Higher precision uses a single affine defect

Over the unramified cubic integral ring, write (w=a+bz+c z^2) in the basis (1,z,z^2), which is unimodular because z is nonscalar mod p. Subtract the first two read rows with coefficients a,b from the third. The resulting rows are ℓ, ℓ∘z, and (c\,ℓ∘z^2). The unscaled three rows are unimodular by the same field argument. Therefore the exact Smith factors are (1,1,p^h), (h=v_p(c)), with a zero third factor if c=0. Equivalently h is the largest integral precision at which w is in the affine span a+bz of the first gap. A primitive state cannot pass all three reads beyond precision h. This characterizes the arbitrary-gap local defect, not whether the clock visits every primitive lifting state.
