# Thirty distinct cubes are the exact robust ternary budget above density one third

Let S be any periodic bank of positive indices with density strictly greater than 1/3. For every 3-power modulus and every residue there are **exactly 30 distinct indices** in S whose cubes sum to that residue. No smaller uniform slot count works. The density 1/3 itself fails even with arbitrarily many slots by keeping only indices divisible by 3.

This completes the lowest-density endpoint of the [thinned ternary curve](https://github.com/eliottcassidy2000/math/blob/93f40af7d4254aa612009be99ebdbc2c356f601f/research/pollock-sharp-density-and-slot-budgets-for-thinned-ternary-banks.md): four slots have sharp density threshold 7/9, five slots 2/3, and at the absolute limiting threshold 1/3 the exact robust slot budget is 30. This is modular and does not prove that 30 cubes from an arbitrary bank give a prescribed integer.

Use Q≥243; this suffices for the smaller moduli by reduction. As before, distinct indices are obtained by choosing representatives in different periods. Unit cubes have two shores modulo nine, each output mass 3/Q, and there are six possible unit cube values mod27, each mass 1/9. Nonunit cubes are 0 mod27; their index mass is at most 1/3. Write rho0 for their admitted mass.

## I. Nonunit-heavy case: rho0 > 7/27

The rescaled bank of indices n/3 with n∈S divisible by three has density 3rho0>7/9. Its four-cube sum covers every ternary residue by the [sharp four-slot theorem](https://github.com/eliottcassidy2000/math/blob/93f40af7d4254aa612009be99ebdbc2c356f601f/research/pollock-sharp-density-and-slot-budgets-for-thinned-ternary-banks.md). There is at least one admitted unit label a modQ (otherwise total density is at most 1/3). Choose r∈{0,...,26} with r a equal to the target modulo27. Use r distinct copies of that unit label. There are 30−r≥4 slots left, all nonunit. After dividing the remaining congruence by 27, four rescaled cubes suffice, even after padding with any 30−r−4 nonunit slots whose values are subtracted first.

## II. Otherwise the unit mass is >2/27

If there is only one possible admitted unit label v modulo27, its conditional support within that coarse label has density > (2/27)/(1/9)=2/3. Two copies therefore fill the entire 2v coset at precision Q by pigeonhole. There must be an admitted nonunit (the single unit label carries at most 1/9). For a target choose the unit count r congruent to target/v mod27, in {2,...,28}. Use r−2 copies of any admitted v, 30−r copies of any nonunit, and use the full two-copy coset to hit the exact residue.

In the remaining case the bank has at least three coarse labels modulo27 with **a pair whose difference is a unit**. If nonunits are present, this follows from 0 and the two distinct unit labels. If not, density >1/3 implies at least four coarse unit labels and both signs occur. Call the coarse set C. By Kneser, **13C fills Z/27**: on any proper stabilizer quotient of size 3 or 9, the projected C has at least two points, so its 13-fold aperiodic sum would have at least 14 points. For quotient 27, it has at least three points, so the lower bound is exactly 27. A proper sum is impossible.

At least one mod-nine unit shore admits mass >1/27. Its output support in its coset group Z/(Q/9) has density >1/9. **Nine copies contain a full coset modulo27**. Indeed, if the stabilizer of the ninefold sum has index d≥9 in that coset group, the projected support has at least d/9+1 points. Kneser gives at least 9(d/9+1)−8=d+1 points, impossible. Therefore d=1 or 3, both yielding the asserted full coset. Take these nine slots, then 13 slots to choose the required coarse residue, and eight arbitrary padding slots, subtracted beforehand. The full coset from the first nine slots corrects the fine residue of the resulting sum. This also shows 22 slots suffice in this particular multishore case.

## III. Sharp example

Keep **all** indices divisible by three, and also every unit index whose cube is 1 mod243, with no other indices. The density is 1/3+1/81=28/81. Request residue 134=26+27·4 mod243. Modulo27 every unit term contributes 1 and every nonunit term contributes 0. Thus a representation with at most 29 terms must contain exactly 26 unit terms (or is already impossible). Those contribute 26 mod243. At most three nonunit terms remain. After dividing by 27 they would be cubes summing to 4 mod9, impossible since each is 0 or ±1 and three such terms cover only −3 through 3. This proves sharpness even without requiring the indices to be distinct.

For this witness the entire output bank modulo 243 is {0,1,27,−27}. A direct count gives
```text
|mB| = sum_{r=0}^{min(m,26)} min(9, 2(m−r)+1).
```
For a fixed residue r mod27 use r copies of 1 (the least nonnegative count). Any larger count r+27j shifts the cofactor by j but costs 27j slots, so it stays inside the interval of cofactor values already accessible at r. In particular the jump at m=25,...,30 has sizes 214,223,231,237,241,243, and the two misses at 29 are 134 and 161. This count was replayed exactly on all 243 residues.

The split keeps both height-free local labels: the 27-coset selects a chart and the next digit is a genuine carry. Compare the [subgroup avoidance model from Erdős #361](https://arxiv.org/html/2612.28414v1#S5.SS1), [periodic unrestricted figurate avoidance](https://github.com/eliottcassidy2000/math/commit/9435aa89e92b453b47ef94e4222f344862b1150c), and the [sharply priced multiquadratic Artin mark](https://github.com/eliottcassidy2000/math/blob/77bd0a57b450b950b1d88f2fcff0908f847a4b96/research/lichtenbaum-artin-halving-permutation-lattice-and-two-sum-menus.md). The point is the bounded arity at every finite precision, which unrestricted subset-sum closure alone does not give.
