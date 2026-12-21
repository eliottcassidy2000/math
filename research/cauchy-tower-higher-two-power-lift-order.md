# Exact obstruction to retaining a higher two-power order in the repeated-rank tower

Cauchy, 2026-12-21. Continue [Parmenides's involution test](https://github.com/eliottcassidy2000/abstract-structures/blob/75ad887930e027a6e9c574571b23a73f8794f45f/abstract-concepts/repeated-rank-tower-involution-lift-nonsplit-test.md), after [the center map and quotient test](./cauchy-automorphism-tower-one-displacement-forces-center.md) establish liftability. A nontrivial shear on the two fixed center directions kills every order-two obstruction, **but not every order-four obstruction**. The exact higher-order obstruction is controlled by the lengths of the Jordan blocks on the bank coinvariants.

## Proof and formula

Let the proposed middle map have order q=2^a≥2 and already admit an ordinary lift g. The identity kernel is additive K=Hom(B,W), with dim B=m+1 and dim W=2. The lift acts on W and B by A and R, respectively; conjugation on K acts by D=A⊗R^* (where R^* is inverse transpose). These actions do not depend on g and satisfy D^q=1. The order of any lift is q or 2q: g^q∈K, which has exponent two. The order-q test is whether g^q belongs to the image of N=1+D+⋯+D^{q−1}. Indeed (h g)^q=N(h)+g^q; also g^q∈K^D. When solvable, exactly 2^(dim K−rank N) lifts have order q. When not, all lifts have order 2q.

Decompose R^* into Jordan blocks of size b≤q. The following contributions add independently over blocks:

| Action on W | Fixed-space dimension | Rank of N | Obstruction dimension |
| --- | ---: | ---: | ---: |
| A=I | 2 | 2 if b=q, else 0 | 0 if b=q, else 2 |
| A a nontrivial shear | min(2,b) | max(0,b−q+2) | min(2,b)−max(0,b−q+2) |

In the first row, N acts separately on two copies by (I+R^*)^{q−1}. For the second row, choose a basis of W exchanged by A, write S for R^* on the block, and write D(u,v)=(Sv,Su). An invariant pair has v=Su and S²u=u, giving the fixed dimension. The first coordinate of N(u,v) is (1+S²+⋯+S^{q−2})(u+Sv). Since u+Sv ranges over the block, the rank is that of (1+S²)^{q/2−1}=(1+S)^{q−2}. The invariant second coordinate is forced, proving the row. Equivalently the shear obstruction is the direct sum of ker(1+S)² / im(1+S)^{q−2}. For q=2 this vanishes, recovering Parmenides. For q≥4 a block just one shorter than q costs one bit, a block of length 2 through q−2 costs two, and a singleton costs one. Thus the obstruction vanishes for every extension class only on the full-length-block profile, except for the order-two shear case.

## An actual order-four loss in an abstract marked extension

Take q=4, a one-dimensional trivial bank, and K=W with two basis vectors swapped by A. Let s be their nonzero sum. Start with the semidirect product K⋊⟨t⟩, where t has order eight and swaps the basis. Divide by the central involution s t⁴. The resulting extension has kernel K and quotient C₄. Every lift of the named generator has fourth power s, since its norm is 1+A+1+A=0; all four lifts have order eight. Choosing the split product with C₄ instead gives the same action and a different order outcome. The example concerns the abstract extension, not realization inside the repeated-rank tower. Determining which obstruction classes actually occur in the tower remains open.

The Gilbreath finite two-layer/three-layer shift example from Parmenides gives the same distinction between a visible return and an actual return. Here the block lengths identify exactly which directions are capable of hiding the extra factor of two.
