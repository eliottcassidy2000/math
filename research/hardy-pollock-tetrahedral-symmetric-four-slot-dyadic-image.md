# A solid-symmetry four-summand chart misses 5/12 of its dyadic target class

This tests an actual summand-saving ansatz for the tetrahedral and octahedral Pollock conjectures, not merely a resemblance between counts. Ordinary two-summand congruence coverage is already known in the [archive](https://github.com/eliottcassidy2000/math/blob/128297f1c74e3e7766466b14dd5a49d0d3f0dd00/05-knowledge/results/pollock_erdos50_20261207/PAIR-SELECTORS.md). The new restriction here is that the four names must stay coupled by a central tetrahedron, as in the [four-score solid coordinates](https://github.com/eliottcassidy2000/math/blob/af48d4a078d3554b81ff79ee1958d5eae6b6b1ac/research/hardy-tournament-score-solids-four-state-parity-quotient.md).

Let T(u)=(u³−u)/6 be the centered tetrahedral polynomial (standard index u−1) and O(u)=(2u³+u)/3. Use these four integer indices for a fixed odd center m:

    m+x+y+z, m+x−y−z, m−x+y−z, m−x−y+z.

Both polynomials have exact sums on these indices:

    sum T = 4T(m)+2R,       sum O = 4O(m)+8R,
    R = m(x²+y²+z²)+2xyz.

Indeed displacements sum to zero, their squared sum is four times the norm, and their cubic sum is 24xyz. Switching tetrahedra changes the sign of xyz, and gives the same image (replace one spatial variable by its negative). The two-parity sectors therefore cannot repair the following holes just by switching the solid symmetry.

## Exact dyadic image for a fixed odd center

By writing x=mX, y=mY, z=mZ over Z₂, the normalized residual R/m³ is represented by Q₁=X²+Y²+Z²+2XYZ. Its exact image in Z₂ consists of 0 and nonzero q described by q=4^j u with 4 not dividing u:

    j=0:   u≡1,2,5 mod 8
    j=1:   u≡1,2,5,6,7 mod 8
    j≥2:   u≡1,2,3,5,6 mod 8.

For the proof put Q_c=X²+Y²+Z²+2cXYZ. Direct parity inspection gives the first list for Q₁ on triples not all even, the second for Q₂, and the third for Q_c when 4 divides c. In detail: one odd coordinate gives 1 or 5; two odd coordinates give only 2 for c odd, or 2 and 6 for c even; three odd coordinates give 1 or 5 for c odd, 7 for c=2 mod 4, or 3 for c=0 mod 4. In every listed residue a representative can be chosen so some coordinate has X+cYZ odd: for odd c the residues from the three-odd profiles are already attained with only one odd coordinate. Its partial derivative then has valuation one. Starting with the chosen residue mod 8, adding 2^(k−1) to that coordinate toggles output bit k for k≥3 while leaving earlier bits fixed, giving all higher lifts. If all three coordinates are even, Q_c(2X,2Y,2Z)=4Q_(2c)(X,Y,Z). No not-all-even profile above gives a multiple of 4, so the division test is forced until reaching a listed residue. The zero residual is attained by the zero vector.

The normalized image therefore has Haar measure

    3/8 + (1/4)(5/8) + (5/8)Σ_(j≥2)4^(−j) = 7/12.

Since m³ is an odd unit, this is also the relative measure of allowable residuals in the target coset fixed by the prefactor, for each family. For example with m=1, the residue 3 mod 8 in the normalized residual is impossible, even with arbitrary signed indices and arbitrarily deep congruences. Four coupled slots are more restrictive than even two unrestricted slots. This is a proved obstruction to the **fixed-center symmetric ansatz**, not to choosing the center depending on the target, abandoning the symmetry, or obtaining five positive tetrahedral or seven positive octahedral summands generally.

Direct replay: enumerated triples modulo 2^k, k=3,…,8, and compared every one of the 504 residue outcomes with the recursion. Image sizes: 5,10,19,38,75,150. The 7/12 statement is a dyadic measure, not an asymptotic density claim for positive integer representations. [Brady's seven-octahedral theorem](https://arxiv.org/abs/1509.04316) covers every sufficiently large target; [the results for icosahedral and dodecahedral numbers](https://arxiv.org/abs/2608.08019) address different Pollock bounds.
