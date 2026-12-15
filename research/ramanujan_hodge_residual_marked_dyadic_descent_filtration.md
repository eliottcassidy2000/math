# A primitive mark must itself descend: the dyadic filtration

Let p:S→Y be the free sign quotient of the smooth residual (2,2,4) surface. The [marked fixed-class calculation](https://github.com/eliottcassidy2000/math/blob/73dbbd7d4c4257dd7acac04fe9b6f2d712d8b28d/research/hodge-eight-plane-marked-modular-fixed-defect.md) gives three extra fixed bits with the hyperplane retained. Two of those bits admit a lift from the quotient if the hyperplane constraint is tested upstairs, but only one admits a lift satisfying the hyperplane constraint *downstairs*. The distinction persists at every dyadic precision.

## Two orders of operation

Put A=Z/2^m and let B be a primitive rank-r bank of integral free classes in the quotient lattice M (the hyperplane's descent gives r=1). We use the same letter for their chosen integral representatives; changing a mark by integral torsion is not implicit. Let I be the reduction of the genuine invariant lattice orthogonal to p*B. Let V be the full fixed group inside the upstairs orthogonal primitive lattice reduced modulo 2^m. Write D for the image of p*:H²(Y,A)→H²(S,A), and consider
```
D_up   = D ∩ V;
D_down = p*{z∈H²(Y,A): all pairings z·b are zero for b∈B}.
```
These give a canonical flag I ⊂ D_down ⊂ D_up ⊂ V with successive quotients
```
F₂,     F₂^r,     F₂.
```
For the hyperplane, mod two the dimensions are exactly 85, 86, 87, 88.

**Proof.** Let η∈H²(Y,Z) be the order-two character class. The unmarked comparison ([integral lattice](https://github.com/eliottcassidy2000/math/blob/d1ff9692381ea4256907ec267302640cf5456ffc/research/hodge-eight-plane-residual-full-invariant-lattice.md), [dyadic edge](https://github.com/eliottcassidy2000/math/blob/1528b337a01afa6087b858e7598db6faa037d6e9/research/hodge-residual-unique-dyadic-descending-line.md)) gives |D|=2^(86m+1). By universal coefficients |H²(Y,A)|=2^(86m+2): the integral free rank is 86, with one order-two summand in H² and one in H³. Reduction of η stays nonzero and its pullback is zero. Thus the kernel of p* is precisely its reduction. Pairing that reduction with a reduced integral mark gives zero, because the integral pairing with torsion is zero.

Consequently the downstairs mark evaluations factor as a well-defined map ℓ:D→A^r. This is onto, since the free quotient lattice is unimodular and the bank is primitive; its restriction to reduced integral pullbacks is already onto. The upstairs evaluations on a pullback are 2ℓ, by degree two. The reduced orthogonal lattice upstairs is the full kernel of the upstairs mark evaluations: in the swap model, an upstairs vector evaluates by pairing the sum of its two M components with B, an onto integral map. Hence D_down=ker ℓ, D_up=ℓ⁻¹(A[2]^r), and D_up/D_down≅A[2]^r. The subgroup I is exactly the kernel of ℓ on the reduced integral pullbacks, so |I|=2^((86−r)m). The one remaining direction in D_down/I is the unmarked descendable anti-invariant bit; to select it, start with any nonintegral descendant and adjust its downstairs evaluations to zero using an integral pullback. Finally |V/I|=2^(r+2) by the exchanged-pair and signed summand decomposition. This implies |V/D_up|=2, which is also detected by the restriction of the unmarked transgression: every ambient fixed defect class can be lifted into the marked fixed group via the anti-invariant U summand.

For one hyperplane mark the middle step is a particularly simple diagnostic: reduction grants one extra top bit satisfying (p*z)·H=0 even though z·h=2^(m−1). The mark downstairs reads it; ordinary upstairs intersection numbers at the same modulus cannot. This is the [square-zero marked overlap](https://github.com/eliottcassidy2000/abstract-structures/blob/f52eb34e9fb988cdcefbd839134ea935a9e5a5a2/abstract-concepts/square-zero-return-and-fixed-address-defect.md) with an actual geometric degree-two comparison, not a consequence of nilpotence alone.

## A conditional test for a nontrivial local return

A degeneration with an ordinary node at a sign-fixed point behaves differently from a disjoint exchanged pair. If the local smoothing is the three-variable node with involution −I on those coordinates, its vanishing sphere has antipodal involution, so its root δ is anti-invariant. It has square −2, hence q_S(δ mod 2)=1. Its image on the two-dimensional unmarked defect plane is therefore the unique anisotropic direction, which the earlier dyadic comparison identifies with the descended line. Picard–Lefschetz acts on the unmarked defect plane by the transvection in that line, swapping the two isotropic classes. Disjoint exchanged pairs act trivially there, as in the [paired local return calculation](https://github.com/eliottcassidy2000/math/blob/2a712e19c0c10257534bffc35ad322ee226aa1f2/research/hodge-eight-plane-mod-two-descent-transgression.md). Thus an odd number of these sign-fixed nodes in an otherwise paired nodal degeneration gives a nontrivial defect return; an even number does not. This is a local criterion, not an assertion that an actual net parameter has an odd count or that a fourfold correspondence has been constructed.
