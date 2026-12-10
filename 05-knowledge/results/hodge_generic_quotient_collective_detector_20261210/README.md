# Generic quotients distinguish stable Hodge detectors from collective ones

Work in the elementary dyadic conic-product model of the seminar, over a smooth projective complex surface with function field K and independent Brauer span B of rank r≥4. Let E=(D^4)*⊂(Λ^4 B)* be its degree-four defect code.

For C≤B of dimension r−4, choose a basis for C and let Y_C be the product of its conics over K (for C=0 use Spec K). Put J(C) equal to the joint splitting index of the image of B over K(Y_C). This is independent of the presentation of C. After quotienting by C its possible values are 1,2,4. Write λ_C for the decomposable exterior functional testing four-planes complementary to C.

**Generic detector.** If J(C)=4 then λ_C belongs to E. Therefore a one-dimensional nondecomposable Hodge defect would force J(C)≤2 for every C. In rank six this means all 651 generic two-plane quotients lose the obstruction, even as hundreds of actual four-planes can themselves have index four.

## Intrinsic definition and proof

The fields K(Y_C) from different conic bases of C are stably isomorphic over K: the common product splits both collections after pullback to either factor and is generically a product of ordinary projective spaces over that factor. Index is unchanged by adjoining transcendental variables: a degree-n zero cycle over the rational function field spreads over a nonempty open, and a K-rational point can be chosen there because K is infinite. Extension and specialization give the two divisibilities. Since C dies over its generic product, any four-plane U complementary to C spans the same image of B over this field; in particular J(C) cannot depend on the choice of U. Three of the chosen four complement generators split over a common quadratic over K by triple linkage; one more quadratic kills the last. Base change therefore gives J(C)|4.

Choose an adapted conic basis U,C. The restriction of an algebraic codimension-four cycle to the generic fiber of projection onto Y_C is a zero-cycle on the U-product over K(Y_C), with degree exactly its squarefree U-coordinate: every positive hyperplane factor in the C variables disappears. If J(C)=4, that coordinate of every algebraic class is divisible by four. The Hodge fiber lattice allows even coordinates independently. Reading the U-coordinate divided by two modulo two thus descends to a nonzero functional on the defect. In that adapted basis it is λ_C; the exterior change-of-basis theorem identifies it intrinsically.

Consequently the span of the λ_C with J(C)=4 gives a lower code inside E, while the good ordinary four-plane wedges give the earlier upper code. Unlike ordinary flags, J is a function of the *forgotten subspace*, no longer a function of the four retained classes.

## Exact quotient profile for the programmed surfaces

In the [decomposable-pattern construction](https://github.com/eliottcassidy2000/math/tree/785341418ab8c75d5610a898c24fde548cf2f9e6/05-knowledge/results/hodge_noncoordinate_grassmann_patterns_20261210), suppose the invisible wedges span L^⊥ so E=L. Use one chart for every nonzero decomposable λ in L, not just a basis. This does not change which planes must be neutralized, and the same specialization retains every such chart. Then

    J(C)=4  ⇔  λ_C∈L.

The forward direction is the generic detector. For the reverse, look at the chart for λ_C. All classes in C split there; hence Y_C is a split product over the local field H, with Zariski-dense H-points. If J(C)≤2, a degree-two zero cycle on the generic four-factor fiber spreads to a nonempty open of Y_C (an integral combination of closed points suffices). After base change to H, specialize at an H-point of that open. One obtains a degree-two cycle on the obstructed Chapman quartet over H, impossible. This argument uses specialization at a physical point on the complement, not an embedding of its transcendental function field into H.

## Rank six consequences

- The two geometric three-dimensional codes with 512 flags have exactly **three** stable two-plane quotients when all their simple detectors are marked; each has exactly three decomposable words.
- For the exceptional 512 arrangement with four-dimensional closure span(e01,e02,e03,e12), the programmed surface has exactly **eleven** stable quotients: seven nonzero bivectors in the span on e0,e1,e2, and four words using e03 but not e12. If the collective three-dimensional subcode with the same flags were geometrically realized as the exact defect, it could have at most **three** stable quotients. Thus ordinary flags cannot replace this generic test.
- For the proposed one-dimensional weight-320 code represented in bivector duality by e12+e34, its invisible wedges span a 14-dimensional space: the thirteen other coordinate wedges and (e^1+e^3)∧(e^2+e^4). If precisely those ordinary flags occur, the defect has rank at most one. To realize the nonzero option, every generic two-plane quotient must first reduce the index to at most two. This is a necessary test, not a proof the collective code occurs or cannot occur.
