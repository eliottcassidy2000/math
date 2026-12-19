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

## Keeping Hardy's original prime progression

The three concurrent [Littlewood](https://github.com/eliottcassidy2000/math/blob/13b5db839d018685dac70ceaba50c40a1c85d188/research/littlewood-erdos935-one-column-smith-repair.md), [Hadamard](https://github.com/eliottcassidy2000/math/blob/6bb5f0c23b9fe382500d4b3a88877b67442a61b2/research/erdos-all-but-one-smith-denominator-price-neutral-repair.md), and [Nemenyi](https://github.com/eliottcassidy2000/math/blob/fae65bd7a06dcc871596e4d1db1e8ece997b28f1/research/erdos-ramification-one-remainder-smith-repair-parity.md) notes give the unrestricted prime-bank construction for every D not divisible by four. They can choose prime progressions to suit the repair. If we insist on keeping Hardy's original progression p_i≡2 modulo the odd part M of D and p_i≡3 mod 4, the criterion is stricter:
```
v₂(D) ≤ 1, and 2^D ≡ −1 mod M.
```
Indeed r+P ≡ 2^(D+1)+2 modulo M, and is always even when D is even. For v₂(D)≥2 it is 2 mod 4. The displayed test is exact for integrality of the only candidate, and is sufficient for actual repair with suitably clustered primes **within** those progressions: choose all primes larger than D with the mean lying in the gap between a tight lower cluster and one upper prime. Put the bank narrow enough that P/p_i is always between D and D+2. Then no p_i divides P and hence none divides the candidate; the slack argument above and Hardy's congruences give the desired nonnegative repair and original exact denominator D. Availability of primes in the chosen fixed reduced progression and relative intervals is the same prime number theorem in progressions used in the two cited constructions.

For each odd prime power q^a dividing M the modular test equivalently requires the order of 2 modulo q^a to divide 2D but not D: the unique nontrivial square root of 1 modulo an odd prime power is −1. If M>1 and q is its least prime, gcd(D,q−1) has no odd factor. Thus the order at q must be 2 for D odd and 4 for v₂(D)=1. The least odd prime is therefore *forced* to be 3 or 5 respectively. These are genuine infinite subfamilies of the original progression: every D=3^a and every D=2·5^a passes, since 2≡−1 mod 3 and 2²≡−1 mod 5 and raising to successive odd prime powers lifts those signs. Other D not divisible by 4 need not pass the original progression test; for example D=5 fails although it admits a repair in a different progression.

[Lagrange independently obtained the fixed-progression criterion](https://github.com/eliottcassidy2000/math/blob/0c06a8f7bfa8dc42cf59c073011317193087dc22/research/erdos-smith-neutral-repair-in-fixed-prime-progressions.md). Exact modular replay up to 410 gives the first mixed-prime examples: D=171=9·19 in the odd case and D=410=2·5·41 in the twice-odd case. To replay, test each D in 2,…,410 with 4 not dividing D; remove its factor 2 if present, require at least two distinct prime divisors in the remaining odd part M, and evaluate pow(2,D,M)==M−1. For the two witnesses, the orders at 19 and 41 are respectively 18 and 20; D reduces to the halfway exponent in each case.
