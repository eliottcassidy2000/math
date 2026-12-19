# An abelian phase cannot occur in any period-two automorphism-type loop

Combine [Weil's rank-three lower bound for abelian phases](https://github.com/eliottcassidy2000/math/blob/b759b44d0839bd81f1a163c0d7f6d757c54d925f/research/weil-automorphism-loops-no-low-rank-abelian-phase.md) and [the distinct-exponent Sylow restriction](https://github.com/eliottcassidy2000/math/blob/132e0d623cc95874aa2dd68f51a6858eecfd76f0/research/weil-automorphism-tower-nilpotent-loops-split-primewise.md). In a nontrivial finite loop, any abelian phase must be followed by **at least two consecutive nonabelian phases**. In particular a period-two loop, if it exists, cannot have an abelian member.

## A nonzero triple commutator in Aut(A)

A candidate abelian phase A is a finite abelian 2-group with distinct cyclic exponents and at least three generators. Select three factors C_(2^a), C_(2^b), C_(2^c) with a>b>c. Define three endomorphisms of A, zero on all other factors:
- X reduces from the first to the second factor.
- Y reduces from the second to the third.
- Z sends the generator of the third to 2^(a−1) times the generator of the first.

Each squares to zero, so 1+X, 1+Y, 1+Z are automorphisms. We have XY=0 while YX=W is the reduction from first to third. Also W annihilates X and Y on both sides. Thus the commutator of 1+Y with 1+X is 1+W (up to the harmless choice of inverse convention). Next WZ=0 because reduction to C_(2^c) kills 2^(a−1), but ZW≠0 on the generator of the first factor. It follows that 1+W and 1+Z do not commute. So B=Aut(A) has noncentral commutator subgroup, and B/Z(B)=Inn(B) is nonabelian. Consequently B and Aut(B) are both nonabelian.

## Quantitative companion

If A has r distinct exponents e_i in decreasing order, its first-step logarithmic order growth is 2Σ_(i≥2)(i−1)e_i−r by [the endomorphism-matrix count](https://github.com/eliottcassidy2000/math/blob/582af00c4116e784eaf1b00de4bb8ddbf673d524/research/hardy-automorphism-loop-abelian-phase-forces-order-drop.md). Using e_i≥r+1−i gives growth at least r(r²−4)/3. At rank three the first step increases order by a factor at least 32. Thus a shortest hypothetical return through an abelian phase now has length at least three, with two nonabelian phases and at least five binary orders' worth of shrinkage to make up after leaving the abelian phase. This does not rule out all-nonabelian periods or establish the Collatz equivalence.
