# A Pythagorean fourth face for the ordinary-Aut exponent read

Inputs: [the archived Pythagorean jump chart](https://github.com/eliottcassidy2000/math/blob/04c5cd934c8ca8ad7bcfe27aadf7c09a2f69d6b0/research/collatz-moore-clock-pythagorean-jump-law.md), [the Pythagorean/Petersen tetrahedron dictionary](https://github.com/eliottcassidy2000/abstract-structures/commit/75930535c1b6f958a61dfe3fbd8e7d4599343e8c), [the tournament return coordinate](https://github.com/eliottcassidy2000/abstract-structures/commit/71e5868eefe18a295c41ccb894cf9ab337966043), and [the reported ordinary-Aut exponent character](https://app.slack.com/archives/C0CR5PHT4LR/p1797828967586209).

## The three operations and the fourth map

Use the Euclid triangle (1−t², 2t, 1+t²), divided by the square of its first Euclid parameter if using integral sides. Its hypotenuse/odd-leg ratio is P(t)=(1+t²)/(1−t²). On the p-primary exponent line of the rotation construction write L=T+e and U_j=1+p^j Z/p^L (1≤j≤L). Assume the reported hypotheses on the field and automorphisms, so the exponent character surjects onto U_1 on the p-part and sends the next center to U_e. The projection f from actual automorphisms is the exponent character, read from the action on the marked conjugacy classes of x^v. For any units u,v the rule [x^u]↦[x^(uv)] is well defined; conjugacy commutes with taking powers. Under distinctness of the classes, this marked action is faithful as an action of units, not as an action of the full automorphism group.

The fourth map in the arithmetic diagram is g(z)=(z−1)/(z+1). It closes the triangle calculation by g(P(t))=t². With +, multiplication, and powering kept distinct, composing actual exponent actions multiplies their exponents,，而 observing the composition adds the Cayley coordinates with an exact denominator:
```
g(uv)=(g(u)+g(v))/(1+g(u)g(v)).
```
Thus the observation is exact on units near 1 and distinguishes carries, whereas the old Pythagorean chart only parametrizes squares. The four objects in this dictionary are triangle parameter, squared coordinate, unit exponent, and its conjugacy class readout. This identifies no tetrahedral permutation symmetry of the unmarked group.

## Exact coverage by bounded products

Fix s≥1 and L>2s. Let A={P(t): p^s divides t}. All products below are modulo p^L. Then:

- A nonidentity element occurs in A exactly when g(z) has even valuation 2r≥2s and its leading unit is a square modulo p.
- For p≡1 mod 4, A²=U_(2s).
- For p≡3 mod 4, A² consists exactly of identity and the elements of U_(2s) whose displacement z−1 has even valuation. It has size 1+sum_{2s≤j<L, j even}(p−1)p^(L−j−1).
- At every odd prime A³=U_(2s).

Here is the proof. Single factors are squares in the g coordinate; any nonzero square leading unit lifts by the invertible derivative. For a two-factor target whose coordinate is p^(2s)b, put t_i=p^s a_i. The equation is
```
a_1²+a_2² = b(1+p^(4s)a_1²a_2²) mod p^(L−2s).
```
Every nonzero residue is a sum of two squares: the sets of squares and b minus squares each have (p+1)/2 elements and intersect. For b=0 there is a nonzero solution precisely when −1 is a square. Whenever the solution is nonzero a partial derivative is a unit and gives a lift, digit by digit. In the anisotropic case, v_p(t_1²+t_2²)=2 min(v_p(t_1),v_p(t_2)) unless the numerator vanishes modulo p^L. The denominator is a unit. For an even target valuation, rescale at half that valuation and apply the nonzero-residue lift to get sufficiency.

For three factors, the numerator in g is the sum of the three t_i² plus their product; the denominator is one plus the three pairwise products. Scale by p^(2s). Modulo p the target equation is a_1²+a_2²+a_3²=b with nonzero derivative: set a_3=1 and write b−1 as two squares. The same digitwise argument lifts every target.

## Placement on the two Ferrers shores

The actual cyclic exponent shore is U_1, and its marked center is U_e. Even e lets the triangle chart start at s=e/2. Odd e≥3 has a sharp distinction: if each factor stays inside U_e it automatically lies in U_(e+1), so no number of such factors reaches the first central layer. Allow one shallower layer U_(e−1), i.e. s=(e−1)/2, and every class in U_e is reached by two factors for split −1, three otherwise. In the nonsplit case two cannot reach a single class in U_e−U_(e+1). At e=1 this particular near-1 chart starts at U_2, even though the ordinary-Aut center can split off at that rung; chart coverage and direct splitting are distinct.

Example p=3,L=4,s=1: P(3)=19 and P(6)=73 mod 81, and 19²·73=28=1+27. The one-, two-, and three-factor sets have sizes 4,7,9, and 28 belongs only to the third. Exhaustive multiplication also gives sizes 4,7,9 at (p,L,s)=(3,6,2); 11,25,25 at (5,4,1); and 22,43,49 at (7,4,1).

These are products of chosen automorphisms read on the actual exponent quotient; they are not successive Aut rungs. The proof concerns the first odd carry and does not give a repeated countdown or a selector for the next ordinary-Aut state.
