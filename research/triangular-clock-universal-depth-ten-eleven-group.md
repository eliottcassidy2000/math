# The exact universal group of identities through depths ten and eleven

The two-generator triangular clock is forced as a quotient at relation depth twelve, but not at eleven, as shown by [Shannon's marked counterexample](https://github.com/eliottcassidy2000/math/blob/f6bcb6aab643a31746b38960094976406528ee9e/research/shannon-triangular-clock-sharp-twelve-letter-quotient-threshold.md). Here is the actual universal group below that cutoff. Put a_i=b^i a b^(-i). At both depth ten and depth eleven the group defined by *all* true short identities is exactly
```
U = < a,b | b⁶=1, [a₀,a₁]=1, a₀a₁=a₃a₄ >.
```
The three relators have lengths 6,8,10. Finite models at those depths are quotients of U with no extra short relations; they are not necessarily quotients of the actual clock. The missing length-twelve recurrence would be a₀a₁²a₂²a₃=1, as in [the shared-lattice presentation](https://github.com/eliottcassidy2000/math/blob/main/research/triangular-halting-clock-depth-twelve-presentation.md). The abelianization of U on the original marks is Z×C₆, so the C₅ obstruction is one instance of a whole still-free signed a-coordinate.

## Account for every short identity by its walk

A true relation has signed b count 0 mod 6 and an even number of a-letters. Track each a-letter's signed count at its accumulated b-height, taken mod 6 after using b⁶=1. On the actual clock these letters are translations with vectors ((−1)^i,ζ^i). Every three consecutive vectors form an integral basis; the sole relation among four consecutive vectors is the primitive translate of (1,2,2,1), of weight six.

If there are at most six b-steps and signed b count zero, the closed walk has range at most three. With range three it has six b-steps and at most five a-letters, so every individual signed count vanishes by the weight-six relation bound. Both extrema are visited just once in the cyclic walk, so their single a-blocks cancel and the remaining two adjacent heights commute. With range two all three counts vanish by the basis property. Both extrema cannot each be visited twice: four cyclic gaps between distinct extreme visits would each require at least two b-steps, exceeding six. An extreme visited only once cancels, again leaving adjacent commuting letters. Range zero or one is immediate.

If there are six b-steps of nonzero signed b count, the walk is monotone through all six residues. It suffices to take the increasing direction by inverting a decreasing word. At most five a-letters occur. Triangular balance makes the signed a-total a multiple of three; dihedral parity makes it even. Hence it is zero. Equating the three triangular residue totals and the alternating dihedral total now gives the exact signed count vector
```
(u,u+v,v,−u,−u−v,−v).
```
Its weight is 2(|u|+|v|+|u+v|)≤5. A nonzero solution is therefore a cyclic translate or the negative of (1,1,0,−1,−1,0). After merging the two ends of the walk cyclically, every occupied height contributes a single a-letter (four are necessary, and the count is even). The resulting word is a conjugate or inverse of the paired relation a₀a₁=a₃a₄; the adjacent commutators make the inverse form identical when the two occupied pairs are internally reversed. A zero count vector gives nothing.

If there are eight or more b-steps, there are at most two a-letters (parity discards the odd case). A true relation with two must use opposite signs at identical triangular residues, and the dihedral balance forces identical parity. They are therefore at the same height mod six and cancel after b⁶. The unsigned zero-letter cases use only b⁶. This exhausts every true identity of length ≤11.

Thus the first missing relation at depth eleven is not simply an omitted pure-rotation word: the two-rail product has acquired an integer a-charge still unconstrained by all local relations. The six-phase CRT mark and the lattice staircase show exactly why the charge first vanishes at the next boundary; the paired relation is a two-lane Ferrers seam. No claim is made about the minimum finite quotient of U that introduces no extra short identity.
