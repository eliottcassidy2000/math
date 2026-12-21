# The quadratic slice stratum splits again over Z_3

For the nine-label split law G=C3², condition an integral Haar-random multiplication slice f∈Z_3[G] on any one fixed residue with zero constant and linear augmentation parts and nonzero quadratic part Q. Let D=v_3(det M_f). The first three probabilities, exactly, are
```
quadratic type          residue rank     D=9     D=10    D=11
rank one                     3           1/3      0      4/27
nondegenerate split          4            0      4/9     4/27
nondegenerate anisotropic    4            0      2/9    10/27
```
There are no smaller valuations. Thus even conditioning on the rank-four entry of the [mod-3 rank census](https://github.com/eliottcassidy2000/math/blob/ec15fefb23a65dcc0b658cc69a2fc721f5836cbe/research/cauchy-elliptic-point-groups-tournament-bank-modular-tensor.md) leaves two determinant distributions. This is a finer statistic than the rank and concerns the slice, not the elliptic Mordell–Weil group.

## First digits of the four character norms

Use the [character-orbit norm valuation decomposition](erdos-elliptic-point-group-determinant-valuation-tails.md). Write A for augmentation, c=A/3 mod 3, and π=ζ_3−1. Because π²=−3(1+π), the character value divided by π², modulo π, in direction ℓ is Q(ℓ)−c. This follows by inserting x=(1+π)^u, y=(1+π)^v for a representative ℓ=(u,v); the first-degree coefficients are already divisible by 3, and so cannot affect the coefficient of π². The four directions are the four projective points, and changing representative sign leaves Q(ℓ) unchanged.

The reference valuation is 9, from four factors of valuation at least two and augmentation of valuation at least one. Add one for c=0, and one for each resonant direction Q(ℓ)=c. The counts of Q(ℓ)=0,1,2 for normal forms x², −x², xy, x²+y² are respectively (1,3,0), (1,0,3), (2,1,1), (0,2,2). The digit c is uniform.

## The next digits really are independent where needed

For f=f₀+3g with residue f₀ fixed, after c is fixed, higher augmentation digits of g are Haar. At a resonant direction the coefficient of π³ varies with the first derivative of g in that direction (times a nonzero scalar), independently of augmentation. For two distinct directions those first derivatives are jointly uniform: augmentation and the two independent derivative functionals on g mod 3 have full rank, as witnessed on 1, x−1, y−1. Hence each resonant direction stops at valuation 3 with probability 2/3, independently for up to two such directions and independently of the next augmentation digit.

When precisely one direction resonates, all subsequent digits of its normalized character value are Haar and independent of higher augmentation: the pair (augmentation, character value) on g maps onto the congruence lattice b≡a mod π. Once c is fixed, the resulting allowed changes in f give independent increments in 9Z_3 and π³Z_3 (the term 9Z_3 is already in π³Z_3). This follows from the explicit polynomial argument in the linked note.

For rank one, c equal to the missing value gives D=9 automatically; c=0 gives baseline 11 and needs both the next augmentation digit and one resonant direction to stop, probability (2/3)². The third value gives baseline 12. For a split nondegenerate form, c≠0 gives baseline 10 with one resonant direction; c=0 gives baseline 12. For an anisotropic form, c=0 gives baseline 10 and just the augmentation can continue; c≠0 gives baseline 11 with two resonant directions. The table follows by averaging over c.

The remaining resonant triple in the rank-one case is not independent. Its three next digits see only a two-dimensional gradient. Keeping that dependence is necessary to extend this table deeper, just as the three legs of a comparison tensor cannot always be budgeted independently.
