# The quadratic wheel repair law holds in windows much shorter than its CRT period

Take the fixed irreducible offset palette and fixed quadratic of the [complete-period rarity law](https://github.com/eliottcassidy2000/math/blob/d192c7dec7dbfeed3df309f19ae23847ad55c0a1/research/littlewood-gilbreath-growing-wheel-repair-count-law.md), with its same exclusions of bad primes. Let p<=z run over the tested good primes. For every fixed 1<=j<=r, where r is the palette size, the same leading constant for exactly j surviving offsets holds **uniformly on every interval of L consecutive indices**, provided
```
L >= exp((log(1+2j)+eta) z/log z)
```
for any fixed eta>0 and z large enough. In particular one does not need windows of the CRT-period size exp((1+o(1))z). This remains a modular rarity statement, not a law for consecutive primes.

For a named subset J of j offsets, let rho_p(J) count its forbidden residues at p; rho_p(J)<=2j. Let N_J(I) count positions in the interval I at which every named offset in J survives. Expand each prime's indicator as one minus the sum of indicators of its forbidden residues. For a selected squarefree product of primes and one forbidden residue per selected prime, CRT gives one class; it occurs L/d+O(1) times in an arbitrary interval, where d is that product. Thus exactly the same product as for a complete period is the main term, and the error satisfies
```
|N_J(I) - L prod_p (1-rho_p(J)/p)| <= prod_p (1+rho_p(J)).
```
The right side is at most (1+2j)^pi(z) = exp((log(1+2j)+o(1)) z/log z). The product on the left is asymptotic to C_J/(log z)^j, by the complete-period law. Any permanently forbidden subset with local factor zero contributes zero exactly. The relative error therefore tends to zero for each contributing subset of size j, uniformly in the interval location.

To get the count with **exactly** j survivors, take the sum of the j-subset joint counts and subtract the overcounts. They are negligible without invoking the larger window threshold for j+1: apply the same inclusion-exclusion bound only on an initial subwheel p<=c z (fixed c<1 chosen so c log(1+2(j+1)) < log(1+2j)+eta). Survival of all j+1 offsets on the full wheel implies survival on that subwheel. The j+1 subset count there is O(L/(log z)^(j+1)) uniformly, since log(cz)~log z and its completion error is small. Summing over the fixed palette bounds all overcounts. Thus the j-subset leading constants add exactly as on a whole period. For r=j there is no overcount to remove.

For j=1 one can also replace log 3 in the sufficient window exponent by (log 3)/2: away from the fixed exceptional primes, a given irreducible quadratic has rho_p=2 at half the primes and rho_p=0 at the other half, by the prime number theorem for fixed arithmetic progressions. The same subwheel argument controls the overcount. This is an improvement in the length needed to see the modular law, not an upper bound on the smallest genuine prime window.
