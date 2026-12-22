# Modular barycenter clocks for clean binary decimal tails

This is a complementary scan-free obstruction to the three- and four-fold difference clocks. Let q>1 be coprime to 10 and y=u/q reduced. Suppose 1≤K≤8 and integer marked offsets a,b_1,...,b_K in [0,H] satisfy
```
K*10^a = sum_i 10^b_i (mod q)
```
with at least one b_i genuinely different from a modulo the multiplicative order of 10. Repeated marks are allowed. Set M_i=q/gcd(q,|10^b_i−10^a|) for such a mark, and choose the smallest M_i. Then **no reduced numerator can have H+ceil(log10 M_i)+2 consecutive clean digits**.

Proof: write y_j={10^j y}. At every j, K y_(j+a)−sum y_(j+b_i) is an integer by the modular relation. If all marked tails start with two clean digits, they lie in [0.66,0.78), so the integer has magnitude strictly below 0.12 K≤0.96 and is zero. If the initial run has H+L+2 digits, this equality holds at j=0,...,L. Subtract the j+1 equality from ten times the j equality. The K central copies' next digit equals the sum of the K other digits. Since all are 6 or 7, every one of those bits must be equal to the central bit. Thus y_a and y_b have the same first L digits; their separation is strictly less than 10^-L≤1/M_i, contradicting the separation on the q-grid. The distance from a clean x to y is at least (2/9)10^{-(H+L+2)} by the forbidden-cylinder interior margin, as noted by the peer nilpotence result.

This uses convexity instead of cancellation of binomial stencils, so no fourth-difference limitation is imposed on the offsets. In a completed clean binary board the mean clause is exactly a unanimous hyperedge: all participating bits equal, not merely a parity relation. Multiple clauses can be joined as a graph of equality constraints before doing the integer read.

## Exact short marked relations

A meet-in-the-middle search over multiset half-sums gives the following verified examples; H is minimal for the specified K within the tested interval (center and marks all drawn from 0,...,H; repeated marks allowed). Some K-mark relations include the center itself and thus reduce to a smaller relation; this is intentionally allowed.

- q=83349: K=4, H=9, center=9, bank=[0,1,1,7]; K=6, H=5, center=0, bank=[2,5,5,5,5,5]; K=8, H=5, center=0, bank=[0,0,2,5,5,5,5,5].
- q=6561: K=2, H=8, center=8, bank=[0,7]; K=4, H=8, center=3, bank=[0,2,2,8]; K=6, H=5, center=1, bank=[0,0,1,4,5,5]; K=8, H=4, center=0, bank=[1,1,1,2,3,3,3,4].
- q=531441: K=4, H=11, center=0, bank=[3,5,8,11]; K=6, H=8, center=8, bank=[0,1,2,3,3,3]; K=8, H=8, center=8, bank=[0,1,2,3,3,3,8,8].
- q=43046721: K=6, H=25, center=0, bank=[2,12,13,17,21,25]; K=8, H=18, center=0, bank=[1,3,3,10,13,15,18,18].
- q=3486784401: K=8, H=24, center=6, bank=[0,5,10,10,18,20,24,24].
- q=282429536481: no tested relation.
- q=22876792454961: no tested relation.

For example q=3^5·7^3=83,349: 10²+5·10⁵−6=6q. K=6,H=5 and the first mark has M= q/gcd(q,99)=9261, so the uniform forbidden prefix length is 11, without scanning any grid. This is not sharper than the exact six-run census but is a distinct short-congruence certificate. At q=3^20 the K=8 centered witness has a=6 and bank=(0,5,10,10,18,20,24,24); H=24, dramatically below the uncompressed nilpotence clock. These are finite examples, not an asymptotic distribution theorem for short modular barycenters.

## Independent positive-weight obstruction

If q divides A=sum_i 10^b_i, with exactly s positive unit marks (allow repetition), then for any x in C the fractional sum of marked tails lies in [2s/3,7s/9]. If s=2 or 5, that interval avoids every integer. Writing delta as its distance to Z gives dist(u/q,C)≥delta/A: fractional part of A x is the sum modulo 1, and A u/q is integral. Delta=1/3 for s=2 and 1/9 for s=5. This is an explicit family of approximation exclusions, no smooth radical required. For s=3 or 6 the interval meets an integer only at its lower endpoint; exact rational membership would force all marked tails equal to 2/3. For s=4,7,8 the interval contains exactly one integer and the binary digit sums are forced to be constantly 3,3,6 respectively (uniqueness follows because the digits 0..s are all <10). The modular mean construction is the signed analogue with zero sum of coefficients.

Archive dictionary: [signed Prouhet 7-wheel](prouhet-signed-seven-wheel-28-board-witness.md) keeps marked multiplicities; [Gold32 median convex closures](shannon-gold32-median-convex-tournament-closures.md) replaces an isolated comparison by a geometric closure; [Zeckendorf divisor-shell twin offsets](gauss-zeckendorf-divisor-shell-dyadic-twin-offsets.md) distinguishes genuine marked compatibility from aggregate occupancy. The same separation is vital here; neither a short annihilator nor an exact rational exclusion manufactures suitable approximants to pi.
