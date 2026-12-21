# Mixed Mumford–Dwork quintic powers: a rational factor veto

Here is a direct way to combine the two linked manuscripts, including a pointwise version that does not assume that two period parameters were chosen independently. This concerns rational Hodge classes, conditional on the algebraicity results in the cited manuscripts, and does not prove integral saturation or anything about the project's unrelated eight-plane cycle search.

**Claim.** Take a Mumford fourfold A covered by Theorem 1.1 of [Experiments on the Hodge conjecture beyond CM](https://github.com/ContinuumCoder/Experiments-on-the-Hodge-conjecture-beyond-CM) at a period with the full Mumford Hodge group. Take a Dwork quintic X whose Hodge group on primitive H³ is the group in §12.2 of [Zheng](https://hexagonmath.org/pdf/2612.04681v1); in particular the generic statement there suffices. At every such pair of points, the Hodge group of their direct sum is the product and every rational Hodge class on A^a × X^b is a sum of products of Hodge classes on the two shores, hence algebraic by the respective self-power theorems. No new mixed cross-shore cycle is required. Same-parameter mirror factors can be included on the Dwork shore using its existing comparisons.

## The rational partition of the simple factors

For A the semisimple Hodge Lie algebra is the rational form of sl₂³ given by the totally real cubic corestriction datum. Its three geometric simple ideals are permuted transitively by rational Galois descent. Thus it is **one** rational simple ideal of dimension 9, not three rational ideals of dimension 3. The Tate factors do not affect the Hodge group.

For X, §12.1–2 gives one Sp₄ and four independent rank-two SL₂ factors after extending coefficients, with the rank-two labels indexed by
```
R repeated versus R distinct,  c = 1 or 2.
```
The labels come from the rational diagonal character decomposition after adjoining ζ₅. Galois multiplies all exponents by units mod five. This preserves repeated versus distinct, as well as the invariant rank-four part. Thus Galois cannot move a rank-two ideal out of its *two*-element label set. The rational Lie ideals of the Dwork group therefore have dimensions 10 and at most 6 for each of the rank-two orbits. Equivalently the geometric A₁ labels on the two shores have different Galois orbit sizes, three versus at most two. Comparing only complex Lie types would miss this.

To justify using the monodromy labels for the Hodge group, choose the stated full-group points. In the very general case the algebraic pairings and repetition comparisons in §12.2 give the upper bound over a splitting field; connected monodromy gives the same lower bound as in Zheng's Lemma 1.3. Projection onto either shore of the joint Hodge group is onto. A proper subdirect rational semisimple Lie algebra would identify a common rational simple quotient by Goursat. The dimensions above exclude this. Connectedness gives equality of the Hodge groups. Taking primitive tensor-word invariants now factors shore by shore over Q, by the direct product action; Künneth and the ambient Tate powers give the asserted result on products.

## Why this is a gluing test, not just an independent-parameter argument

The same local shape sl₂ occurs several times on both sides. A proposed matching must descend in the actual common rational frame, so it must match entire Galois orbits. This is analogous to the [marked Prym comparison](hadamard-riesel-prym-nonprimitive-fixed-prym-polarization.md): equal split ranks do not supply the named overlap. Here the additional mark is the Galois orbit of an ideal, and forgetting it creates false candidates for mixed correspondences. The two exceptional Mumford classes on A² remain necessary on their own shore; this veto does not remove them or upgrade their rational cycle classes to integral ones.

At special Dwork or Mumford points where the separate Hodge groups drop, this particular full-group argument does not decide the new possible gluing. A follow-up is to identify which rational simple orbits survive at a concrete jump and then test for a genuinely shared quotient.
