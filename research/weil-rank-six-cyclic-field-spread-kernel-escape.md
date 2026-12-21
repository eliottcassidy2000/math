# A cyclic rank-six probe corner must escape its field-spread lines

This is a filter for the open seven-probe corner in [the border reduction](lagrange-tower-seven-probes-corank-one-pencil-and-border-test.md), after [leg twists and transpositions are excluded](euler-rank-six-three-leg-no-twisted-transposition.md). It neither constructs nor rules out a general seven-probe witness.

Let V=F₂⁶ and T be a cyclically invariant trilinear form on V³. Assume rank five for every nonzero first slice, the required perfect matching f on the 63 nonzero points (T(x,f(x),−)=0), and one linear border, namely a bilinear form B satisfying B(x,f(x))=1. The other matching on the same slice is f⁻¹ by cyclic symmetry. Thus the two border systems in cyclic coordinates are equivalent by transposing B. Set W(x,y,z)=T(x,y,z)+T(y,x,z); cyclic invariance makes W alternating in all three legs.

**Field-spread filter.** Suppose there is a vector-space identification V=F₄³ in which W=Tr(F₄/F₂)(c det₍F₄₎) for some c≠0. Then f cannot preserve the F₄-lines. In particular f is not an involution, and at least three named null edges leave their source F₄-lines.

For independent x,y over F₄, the determinant in z is onto F₄, and its trace against c is nonzero as a linear functional. Hence W(x,y,−)=0 exactly when x,y are F₄-dependent (for nonzero x). It follows that any null edge lying on a line is reciprocal: on that line T(x,y,−)=T(y,x,−). Conversely any reciprocal edge has W(x,y,−)=0, so it lies on a line. If f preserves every line, its restriction on the three nonzero points of each line is therefore either the identity or a transposition.

Write q(x)=B(x,x). On an identity line all three q values are 1. On a transposition line write the swapped points u,v and the fixed point w=u+v. The border gives B(u,v)=B(v,u)=1 and q(w)=1. Therefore q(u)+q(v)=q(w)=1: exactly one nonzero point of that line has q=0. The 21 field lines partition the nonzero points, so q has at most 22 zeros including the origin, and contains no complete field line in its zero set.

But a homogeneous-at-zero binary quadratic form on six variables with at most 22 zeros has exactly 16 zeros forming a four-dimensional subspace U. To see it, let the polar form have rank 2s. If q is nonzero on the radical, translation balances it. Otherwise it descends to the nondegenerate quotient, whose signed sum has magnitude 2ˢ (square the sum and sum the polar characters). Hence its zero count in V is 32±2^(5−s). For s=0 the only radical-zero case is q=0; for s≥1 the only possibility at most 22 is 16, with s=1 and with no nonzero zero in the two-dimensional quotient. Thus U is the radical. For any ω∈F₄ outside F₂, dim(U∩ωU)≥2. A nonzero x in that intersection gives x and ω⁻¹x in U, so their binary span is the full field line F₄x. Contradiction.

The escape count follows because every permutation cycle of length at least three has only cross-line edges (a same-line edge is reciprocal). The proof uses no enumeration of 6×6×6 tensors. It rules out the natural cyclic construction in which the null partner stays on the field-spread line cut out by the alternating part, not cyclic-only tensors with escaping null edges or other 3-forms.

## A filter for the asymmetric search

In any chart, for a matching f with a linear border and any binary subspace U of dimension r≥2, the restriction f|U must have Boolean degree at least r−1, in all output coordinates jointly. Indeed B(x,f(x)) on U is the nonzero indicator, of degree r, whereas its degree is at most 1+deg(f|U). In particular, even a globally highly nonlinear candidate fails if it is linear on a single three-dimensional subspace through zero. This is the local version of the existing global border-degree test and applies independently to either available border.
