# The cancelling mixed derivative leaves an exact product law

For the [affine-lift family](https://github.com/eliottcassidy2000/math/blob/42fef15e3abc7b67e22eaed60b6144820ecfc73f/research/markoff-hurwitz-affine-lift-split-mixed-term.md), let E=3^m, m≥1, and consider b=Ec with c a 3-adic unit. On the full unit torus change coordinates to X=x,Y=x²y,Z=x²y²z, a Haar-preserving triangular change. Then xyz=XZ/Y. For a≡1 mod 3 there are three residue-root balls, with exactly one positive sign among (X,Y,Z). Writing t=XZ/Y, its sign is always +1. After dividing the change in polynomial value by 3^(m+1), the derivatives mod 3 on the three sign-ball parameters are
```
(epsilon_X−c, epsilon_Y+c, epsilon_Z−c).
```
Thus cancellation in all directions is possible in exactly one ball: signs (−,+,−), c≡−1 mod 3. In the other unit balls at least one coordinate is an onto isometric control after scaling. This follows by expanding each unit as its sign times 1+3h; after scaling the reduced difference quotient is the displayed coefficient, with all nonlinear terms contracting. As in the earlier split, admissibility of the prescribed value modulo 3^(m+1) must be checked first.

## Condition on the named mixed monomial

On the critical ball use coordinates (X,Z,t), with independent uniform Haar units in the prescribed sign classes. Put D=3^(m+1). Then Y=XZ/t, and the exact expression is
```
F = a−t^E−bt + (X^E+t^E)(Z^E+t^E)/t^E.
```
For each fixed t, the two factors (X^E+t^E)/D and (Z^E+t^E)/(D t^E) are independent uniform elements of Z_3. This follows from the principal-unit powering isometry, since X,Z are negative-sign units and t is positive-sign. Thus the three-variable singular lift is exactly a **one-variable shift plus a product of two independent uniform integers**. Conditioning did not discard the mixed monomial.

For depth k≤2m+2 the conditional zero probability is simply the indicator that t^E+bt−a vanishes mod 3^k. For k>2m+2 the probability is zero unless D² divides this target. Otherwise put L=k−2m−2 and z=(t^E+bt−a)/D². If v_3(z)=h<L, the conditional zero probability is (2/3)(h+1)3^(−L). If z≡0 mod 3^L it is (1+2L/3)3^(−L). Proof: sum over the valuation i of the first uniform factor; for i<L its mass is (2/3)3^(−i), and solving for the other factor costs 3^(−(L−i)) when i≤v_3(z). The first factor zero mod 3^L gives the additional 3^(−L) term only in the zero case. Multiply the average over t by 3^(3k−3) to count solutions in this original residue ball.

This is an exact finite-level reduction in the active mixed derivative case, not an asymptotic over number fields. It complements the [all-extension transport law](https://github.com/eliottcassidy2000/math/blob/706f26661c4129a8082d4fc9b5db64745d31b19a/research/triangular-markoff-all-extension-compatible-transport.md): the marked exponent lattice controls the tame charts, but the named unit product uncovers the remaining wild lift law.

## Exact resonant target distribution

Choose c=−1 and a=1−E, so the one-variable target is f(t)=t^E−Et−1+E. Write t=1+3h with h uniform in Z_3. For i=2,…,E, v_3(binomial(E,i))=m−v_3(i) by the identity binomial(E,i)=(E/i)binomial(E−1,i−1) and Lucas's theorem. Thus f(1+3h)/3^(m+2) is integral and reduces to h²(1+h) mod 3: only i=2,3 attain the minimal scale and their normalized coefficients are both 1 mod 3. On h≡1 the normalized value is a unit. On h≡−1 its derivative is a unit and its values are uniform in 3Z_3 by the lifted isometry. On h≡0, h≠0, the quadratic term strictly dominates all higher terms, so the normalized valuation is 2v_3(h). Therefore the unconditional valuation of the normalized target is a mixture of three equally weighted laws: zero; 1+J; and 2+2J, where P(J=j)=(2/3)3^(−j), j≥0. This yields closed lift counts by plugging the explicit geometric distribution into the product law above.
