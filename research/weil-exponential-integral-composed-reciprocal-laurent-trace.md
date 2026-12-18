# Exact Laurent trace gate after a reciprocal polynomial composition

Start from the [two-pole trace criterion](https://github.com/eliottcassidy2000/math/blob/38617f6b98498340daa6e77a1ecda66acb267b75/research/exponential-integral-laurent-two-pole-local-trace.md) and the [generic instability calculation](https://github.com/eliottcassidy2000/math/blob/9f916b97bf21f6e7eb0d15ab3e7a10f1acb47967/research/exponential-integral-two-pole-gate-gcd-and-branch-instability.md). For q=Q(x^d+x^(−d)), where Q is polynomial of degree ℓ≥1, take Laurent primitives with |j|<dℓ. The residue gate means constant trace near one marked pole, not merely cancellation between the two poles.

Suppose Q(2) is a regular value of Q and Q(2)≠Q(−2). Then the precise surviving nonconstant directions are:
- all x^j with d not dividing j;
- the ℓ−1 reciprocal-even combinations x^(dk)+x^(−dk), 1≤k<ℓ.
There are exactly **2ℓ(d−1)+ℓ−1** live directions. All other directions in the strict window fail the local trace test.

There is a second sufficient condition: Q(2)=Q(−2) is regular, ℓ≥3, and Q's monodromy is 2-transitive. The same classification then holds. A coinciding branch value need not save a direction.

## Proof via the actual branch flips

Write z=x^d and y=z+z^(−1). Above a sufficiently large regular t, the cluster near x=0 contains the full d-sheet rotation orbit for the small z over each y with Q(y)=t. Thus the trace kills precisely the nonmultiples of d *before testing the other modes*. The invariant remainder is a Laurent polynomial B(z) of exponents |k|<ℓ, with weighted trace d times the sum of B over the chosen small-z labels. Reciprocal-even expressions B(z)=B(1/z) are polynomials in y of degree less than ℓ. Their sum over all roots of Q(y)=t is constant by Newton's identities, since only the constant coefficient of that degree-ℓ polynomial varies with t.

Now follow the selected z-branches. Over the regular value Q(2), a small loop swaps z with 1/z exactly for the y-root that equals 2, and nowhere else when Q(−2) is distinct. There is no permutation of the y-roots, since the value is regular. Thus the monodromy gives one *pure flip* within a reciprocal pair. Transitivity of the y-cover and conjugation give such a flip at each chosen y-root, independent of the others. A constant marked trace is invariant under the flip, so B(z)=B(1/z) on that branch, hence identically as a Laurent polynomial. This proves necessity.

When both endpoints share a regular value, the same loop flips just those two pairs. 2-transitivity of the y-monodromy and conjugation give the simultaneous flip on any pair of distinct labels. If f_i is the reciprocal-odd difference on label i, invariance now forces f_i+f_j=0 for every distinct i,j. Three labels force every f_i to vanish in characteristic zero. Keeping only the parity of the total number of flips would miss this case.

## Sharp fixtures

- For d=12 and Q(y)=y²+y the window has 46 nonconstant directions and exactly **45** survive. The one rejected mode is x^12−x^(−12); already the first residue at x=0 is 24. A polynomial perturbation preserving the rotation does not kill the other 45.
- For Q(y)=y² the two values collide and only two y-labels exist. Indeed q=x^(2d)+2+x^(−2d), so all 4d−2 nonconstant directions survive by the doubled rotation. For d=12 this is 46, not 45.
- For Q(y)=y³−4y the common value is zero and is regular (the three roots −2,0,2 are simple). The two finite critical values are distinct, so the y-monodromy is S₃. In z-coordinates q=z³−z−z^(−1)+z^(−3). The residue rows m=1,2 on the odd directions z−z^(−1), z²−z^(−2) are diagonal with entries −2 and −4 before the lift to x. At d=12 this leaves **68 of 70** directions.

This uses the [actual common-slot mark](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/phase-window-common-physical-witness.md), the [marked transition versus mere sizes](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/marked-markov-seam-and-truncation-tower.md), and the [residue-tree distinction between outer and inner phases](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md). It verifies which primitives reach the Laurent extension of the [short exponential-integral proof](https://hexagonmath.org/abs/2612.03322v1); it does not by itself prove that an arbitrary marked contour integral is a nonzero function, or say what happens outside the gate.
