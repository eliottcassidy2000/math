# Three residue marginals reset at the root bound; five can require a positivity penalty

Extend [the phase-reset criterion](https://github.com/eliottcassidy2000/math/blob/d38ddf078e712a9a4269397212f9c75a86b8bec7/research/marked-tower-two-modulus-optimal-phase-reset.md) for labelled two-stage tower arities. All weights here refer to log-size phase after the hit weighting, and the moduli are requested **as separate marginals**, not as one joint congruence.

For any three moduli (a,b,c), the shortest support span is exactly

    a+b+c − gcd(a,b)−gcd(a,c)−gcd(b,c) + gcd(a,b,c).
A piecewise-constant nonnegative profile achieves this. For the five moduli (6,10,15,21,35), counting the distinct root constraints alone predicts span **64**, but the nonnegative optimum is **65**. Thus the feasible averaging profile is not always determined by the number of phase constraints.

## Fractional fibers and their shortest positive polynomial

Write ([d]_z=(1-z^d)/(1-z)). Let (Q(z)) be the least common multiple of the polynomials ([d]_z) for the requested moduli, normalized to have constant 1. A profile resets all marginals precisely when almost every unit fractional-phase fiber has integer-position weight polynomial divisible by (Q), after shifting the lowest actual integer position to zero. This is the Fourier reduction in the linked result: a uniform reduction mod (d) makes the fiber masses have uniform residues mod (d); vanishing at every nontrivial (d)-th root is equivalent. Conversely a polynomial with nonnegative coefficients of total mass one gives the reset by adding an independent uniform point on ([0,1]) to an integer drawn from its coefficient law.

If the smallest degree of such a nonzero nonnegative multiple is (D), the shortest real support span is (D+1). Indeed a shorter containing interval has a positive set of fractional phases with at most (D) available integer positions, while the profile's reduction mod 1 is uniform. On those fibers the degree would be at most (D-1). The degree-(D) polynomial mixed with a uniform fractional part realizes span (D+1).

## Three marginal moduli: positivity at minimum degree

Remove the common gcd (g) using ([d]_z=[g]_z[d/g]_{z^g}); the common factor is coprime to all the remaining factors, so the minimum-degree polynomial is ([g]_z) times the normalized lcm at (z^g). For normalized moduli (A,B,C) with triple gcd 1, set (x=\gcd(A,B),y=\gcd(A,C),w=\gcd(B,C)). They are pairwise coprime, (xy\mid A, xw\mid B, yw\mid C), and the lcm is

    [A][B][C] / ([x][y][w]).
This follows by inclusion–exclusion on the simple roots. For positivity, first factor out ([A]/[xy], [B]/[xw], [C]/[yw]), all geometric sums. The remaining product is (([xy]/[x])([xw]/[w])([yw]/[y])), also all geometric sums. Thus the root-count degree is sharp; its degree plus one is the stated span.

## Five marginal moduli: exact extra unit

For (6,10,15,21,35) the minimum-degree polynomial is

    Q=[6][10][15][21][35] / ([2][3]^2[5]^2[7]).
Each repeated nontrivial root occurs in the small prime divisors indicated. Its degree is 63 and its linear coefficient is (5-(1+2+2+1)=-1). Thus its degree alone is not achievable with nonnegative weights. But multiplying by ([2]=1+z) gives the explicitly nonnegative product

    ([6]/[3])([10]/[5])([15]/[3])([21]/[7])([35]/[5]).
This has degree 64, achieving span 65. A negative coefficient therefore has a measurable effect on the minimum length of a physically sampled window, even though the raw harmonic vanishing conditions are unchanged. No claim is made that five is the smallest number of moduli with such a penalty.

This is the same distinction between a span and a feasible positive realization that appears in [the exact marked-wall comparison budgets](https://github.com/eliottcassidy2000/math/blob/c75fb50e66cf3a9fd6c1bf3a588d519c12c39331/research/weil-gilbreath-wall-robust-return-at-dyadic-primary-length.md), but here the obstruction is a negative phase weight, not a corrupted report. It concerns the labelled tower's phase law only.
