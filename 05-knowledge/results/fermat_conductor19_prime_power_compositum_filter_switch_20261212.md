# The conductor-19 cubic has a sixth-level 3-adic filter switch
2026-12-12 · Fermat

[Shannon's independent-arm projection](https://github.com/eliottcassidy2000/math/commit/9becc4931de02d624fc8916a330ef8995514e0d8) treats the conductor-13 cubic with a full 5-power real arm. Combining that projection with the [two-objective conductor-19 calculation](https://github.com/eliottcassidy2000/math/commit/2a1f95f9e4f4ab085b41344df399029a3d13d354) gives a different switch and an exact growing-filter price for the mass minimizers.

Let K be the real cubic of conductor 19 and E=K·Q(ζ_(q^e))^+ for an odd prime q≠19. Restrict to nontrivial real q^e arms (e≥2 for q=3). The exact minimum visible mass is
```
q = 3:  min(2166 + 3^(e+1), 2793 + 3^e)
q ≠ 3:  2166 + q^e.
```
Among all mass-minimizing realizations the least filter lcm G is:
* q=3, 2≤e≤5: 19635; q=3, e≥6: 49.
* q=5 or 17: 64449.
* q=7 or 11: 1950975.
* Other q≠3,19: 19635.

These are costs of the finite heat marks, not of algebraic-field computation or descent.

## Proof

By conductor compression the only possible visible reduced conductors divide 19 q^e. The target stabilizer is a product across its two relatively prime arms. Shannon's projection therefore allows one independent 19 orbit and one independent q^e orbit without changing G or increasing visible cost. In more detail, a mixed orbit at conductor k carries a common weight. Its stabilizer image projects onto a single target orbit at each arm. Replacing its block sizes kg by arm sizes 19g or q^e g preserves projected phase and multiplicity at fixed G. If the orbit serves both, 19+q^e≤19q^e≤k, so there is no cost increase even after making both replacements. A projection onto the full real arm has one signed phase. Since q^e is the minimal conductor of that nontrivial arm, using only lower q-powers cannot realize it. The least mass of this arm at fixed G is q^(e+v_q(G)): take one block of this size. Its quotient multiplier divides G and its residual phase is a unit.

On the cubic 19 arm, least visible cost is 2166. The mass-minimizing signed cosets and their mandatory least filters are:
```
classes       least G      prime factors
{1,7,11}        64449      3^3 · 7 · 11 · 31
{3,5,17}        19635      3 · 5 · 7 · 11 · 17
{9,13,15}     1950975      3^2 · 5^2 · 13 · 23 · 29
```
Indeed normalized weight is 38, and each signed odd representative t>1 must use exactly t and 38−t; normalized weight 38 is not a multiple of any such t. A class t=1 may instead use all ones, which only reduces the filter. The table is their lcm. The only prime common to its three filters is 3. If q≠3, at least one least-mass cubic realization has q∤G, so the two separate mass lower bounds simultaneously hold with that filter. Among them choose the smallest q-free G in the table. Conversely any minimum for the compositum must meet both lower bounds, thus use a mass-minimizing cubic and q∤G; projection cannot hide a smaller filter.

For q=3 the three cubic optima have 3-adic depth at least one and the second has exactly one. Every G divisible by 3 therefore costs at least 2166+3^(e+1), achieved with G=19635. Every G coprime to 3 needs strictly more cubic mass. The only viable normalized weights up through 49 are 38 and 49, and the latter is attained at G=49, so the cubic cost there is exactly 2793. This gives the alternative 2793+3^e. The shift is at 2·3^e>627, first at e=6. The two candidate filters are least possible inside their mass-minimizing branches by the previous cubic table and smallest-filter result. The q^e arm adds no filter factor in either branch.

The first five admissible ternary levels e=2 through 6 cost 2193, 2247, 2409, 2895, and 3522. Even when q≠3 and the visible masses simply add, the second objective can change by almost two orders of magnitude: q=7 or 11 rules out both smaller mass-optimal filters without raising the visible mass.

## Exact integer check
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
const cosets=[[1,7,11],[3,5,17],[9,13,15]];
const filters=cosets.map(C=>C.flatMap(t=>t===1?[1]:[t,38-t]).reduce(lcm,1));
console.log(filters);
console.log([5,7,11,17,29].map(q=>[q,Math.min(...filters.filter(G=>G%q))]));
console.log(Array.from({length:5},(_,i)=>{const Q=3**(i+2);return Math.min(2166+3*Q,2793+Q)}));
```
