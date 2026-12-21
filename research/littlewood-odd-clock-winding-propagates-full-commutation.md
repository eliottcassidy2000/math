# Winding forces the odd clock's translations to commute

The [ten-letter triangular closure](https://github.com/eliottcassidy2000/math/blob/0dc6014ab94cd8b6e1e47d152e5cdb4320da09fb/research/littlewood-triangular-depth-eleven-unrestricted-minimum.md) and [Shannon's independent proof](https://github.com/eliottcassidy2000/math/blob/528b7bd258f923dfe09bfd09881c4b6bca30be13/research/shannon-triangular-depth-ten-forces-abelian-depth-eleven-exact-all-models.md) have a general extension. For the reduced cycle of odd length ℓ≥3, at relation depth
```
  2ℓ+4   when ℓ ≡ 3 mod 4,
  2ℓ+6   when ℓ ≡ 1 mod 4,
```
all 2ℓ translation conjugates are forced to commute in every marked model. In the first class this is sharp: directly before the first winding [noncommuting models exist](https://github.com/eliottcassidy2000/math/blob/d47d65f7ee6150ef8f4618aec77e28aa716ac0c8/research/heraclitus-odd-clock-pre-winding-nonabelian-commutation-envelope.md). The second class may close two letters earlier; that is not shown here.

## Even-distance propagation

Index the height names cyclically mod 2ℓ and write antipodes with a prime. A short commutator test forces all circular distances ≤r=⌊L/4⌋−1 to commute. The winding test through depth 2ℓ+4 also gives, whenever X,Y have opposite parity and are not antipodes,
`X Y = Y' X'`.
Choose the direction around the cycle in which Y is met before X', then place positive letters at X,Y and negative ones at X',Y' in the single full turn. The reduced-cycle coordinates cancel at antipodes; the alternating signs sum to zero because X,Y have opposite parity. Moving the start height just conjugates the resulting identity.

Put ℓ=2k+1. Under the displayed depth bound let t=k if k is odd, or t=k+1 if k is even. In either case t is odd and t≤r. For any even circular distance q>r set j=ℓ−q. Then j is positive odd, j≤r, and t+j<ℓ. Choose six marks at
```
 A=0, B=t, C=t+j, D=ℓ, E=ℓ+t, F=ℓ+t+j.
```
The gaps t,j,ℓ−t−j are all ≤r: in the odd-k case the third gap is k+1−j≤k; in the even-k case it is k−j≤k+1. Thus the winding identities can be read as AB=DE, BC=EF, CD=FA; the reversals on the right are valid by the already-known commutations within each adjacent pair. Now
```
 C E^(-1) A B = E^(-1) B C A = E^(-1) C A B
```
as in the triangle. It gives [C,E]=1, a pair at distance ℓ−j=q. Rotating proves every even distance, including those beyond the original commutator budget.

## Close the odd distances

Write the even names U_i and their antipodes V_i. The even-distance result means that the U's commute with one another and the V's commute with one another. The same winding test gives U_i V_j=U_j V_i for i≠j. Choose j with V_j a neighbor of U_i. Since U_i commutes with U_j and V_j, this identity gives commutation of the antipodes U_i,V_i. Then for all j, V_j=U_i^(-1)U_j V_i commutes with U_i. All translations commute.

The abelian observation staircase is therefore the entire translation presentation in this range, not just an assumed linear shadow. Specifically for depths between this bound and 4ℓ−1 the universal marked test group has the intermediate rank-ℓ+1 register with its cyclic phase action, using the [exact staircase](https://github.com/eliottcassidy2000/abstract-structures/blob/c941af77961fd8c7126129f23bd3f66ee90c485a/abstract-concepts/automorphism-tower-halting/cyclotomic-common-mark-companion-presentation.md). It is a full relation-envelope result, not an ordinary Aut halting reduction.
