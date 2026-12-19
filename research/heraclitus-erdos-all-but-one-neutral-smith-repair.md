# A cost-neutral Smith repair for all-but-one channels

This answers the one-extra-remainder test in [Hardy's J−I example](https://github.com/eliottcassidy2000/math/blob/ebab6026fdf16896c94a99eba6443cc23923c79c/research/hardy-erdos935-ramification-hypergraph-fractional-covers.md#all-but-one-channels-force-any-prescribed-denominator). It concerns integer allocations in the denominator-cleared LP, not prime-valued site realization.

Take D+1 close distinct odd comparison primes p_i, let r be their product and P their sum, and use the existing all-but-one remainders p_i, priced r+p_i. Assume r>(D−1)P and the strict positive primal and dual hypotheses of that construction. The unique possible genuinely new, cost-neutral remainder is
```
s = (r+P)/D,
```
and it must be an integer below r and coprime to r. If it exists, the minimal clearing factor for integrality of the new optimum is governed by a single residue and a slack bound.

Indeed the positive optimal dual weight at obligation j is y_j=(r+P)/D−p_j. A new column of support T is neutral precisely if its price equals ∑_{j in T} y_j; a positive surplus price makes it unusable at the optimum. A negative surplus strictly lowers the optimum, since the old optimum uses every column with positive coefficient and its square basis is invertible. If t=|T|≤D−1, neutrality would require s=t(r+P)/D−∑_T p_j−r<0 by the size hypothesis. If t=D, it gives the already-existing missing prime. The only remaining t=D+1 gives the displayed candidate. Its support really is full only if gcd(s,r)=1, since the inputs are actual remainder labels, not arbitrary new columns.

Clear the demands using Hardy's scale 2L, giving positive integer u_i and U=Σu_i. If the neutral full-support column is used z times, the old column counts satisfy
```
x_i = (U−z)/D − u_i.
```
This follows by summing the equality constraints first. The dual weights are positive so every optimal solution must meet all demands with equality. Hence the new optimum has a nonnegative integral allocation iff an integer z meets
```
z ≡ U (mod D),   0 ≤ z ≤ U−D max_i u_i .
```
Equivalently, compare the least nonnegative residue U mod D to that upper bound. For a further scale h the same test replaces U and all u_i by h times their values. In particular no further scale is required whenever the unscaled slack is at least D−1. In a sufficiently narrow prime interval this last inequality is automatic: if q_max is the largest q_i=(p_i−1)/2 and q' is any other, then u_min=L/q_max≥q'/gcd(q',q_max)≥q'/(q_max−q'), while u_max/u_min approaches 1 uniformly as the relative width shrinks. Thus U−D u_max≥(D+1−D u_max/u_min)u_min can be made bigger than D−1.

**Repair example.** D=2 and primes 103, 107, 127 give r=1,399,667, P=337 and the unique neutral remainder 700,002 (coprime to r). With L=56,763 the cleared demands are (1,113,1,071,901). The old optimum has half-integer coordinates. The new full-support remainder with multiplicity 1 and old multiplicities (429,471,641) meet all three demands exactly at the original optimum. Positivity of the primal is witnessed by the listed positive counts plus half; positivity of the unscaled dual follows from y_i=700,002−p_i.

**An infinite obstruction to this repair.** If 4 divides D and all p_i≡3 mod 4 as in Hardy's forced-denominator family, there are D+1 odd primes, an odd number, so r≡3 and P≡3(D+1)≡3 mod 4. Thus r+P≡2 mod 4 and no neutral new remainder exists. In that family one cannot remove the Smith denominator with a single new remainder while leaving the optimum unchanged.

The obstruction and example are about the LP's integer repair and its actual residue menu. They make no arithmetic existence assertion about the consecutive integer sites in #935.
