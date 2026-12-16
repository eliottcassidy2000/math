# The two Beal covers have an exact degree-24 common quotient

Use the [preprint's two maps, §3.1](https://github.com/openai/math/blob/d8a83e95f2784780115951f4e26343f0de305676/preprints/Beals-conjecture-and-primes-of-order-three-December-14-2026/paper.pdf). Work over K=Q(i,ζ₃); let W=U³, r=(W−1)/(W+1), and t=(W−i)/(W+i) so D=r² and X=t⁴. The involution W↦1/W fixes D; in the t-coordinate it sends t to −1/t (compute by substitution), so it sends X to X^−1. The degree-four rotations t↦it fix X. These generate the dihedral group of order eight on K(t). Therefore
```
  K(D) ∩ K(X) = K(X + X^−1),    K(D,X)=K(t)=K(U³).
```
For the first equality, the two fields are the fixed fields of the reflection and the rotations; their intersection is fixed by the generated group, and X+X^−1 is visibly an invariant of degree eight in t. For the compositum, K(t)/K(D) has degree two and the reflection does not fix X. The common quotient has degree **24** as a map of U, while observing both base values generically recovers the single cubic coordinate U³. The loss is not two independently selectable bits: X chooses between X and X^−1 on the D fiber, while both reads still forget the same threefold choice of U.

Explicitly the discriminating sheet is lost exactly at X=±1 or at the coincident D branches r=0,∞; equalities here refer to points on the projective line and its characteristic-zero normalization. More concretely, generically the pair (D,X) recovers t unless the involution fixes X (at X=±1); the two algebraic spans above are generic identities, not a claim every ramified special fiber has the same cardinality. In t the common quotient is unramified away from X=0,∞,±1: each rotation-fixed pole is of index four, and over X+X^−1=±2 each of the four t-points has index two. Composing with U³ adds its two index-three poles where t=±1, both above X=1. Thus on the U-line the branch-index lists over X+X^−1=∞,2,−2 are respectively
```
   (4,4,4,4,4,4),   (6,6,2,2,2,2,2,2),   (2 repeated 12 times).
```
Their ramification excesses 18+16+12=46 equal 2·24−2. This gives a structural 24 distinct from a constant introduced by rounding a height inequality. It uses the marked involution in exactly the sense of paired converse sheets: the quotient read preserves a relation, but not which sheet supplied it. No assertion about the imported spectral inequality is made.
