# Empty intervals of linear size in quadratic repair wheels

The [typical spacing](https://github.com/eliottcassidy2000/math/blob/de4a5817b3a1e663a2996f69dc4fd5c04bfd4caa/research/hardy-gilbreath-growing-wheel-poisson-repair-spacing.md) is order log z, but worst translates can have **no repairable index on a whole interval of length c z**. This improves the one-prime-per-position lower scale z/log z by first using small primes to eliminate nearly all obligations. It is an unconditional CRT construction, not a prime-gap claim or an upper bound for the worst translate.

Use the same fixed integral quadratic F, distinct finite nonempty offset palette E with each F+e irreducible, and fixed good-prime exclusions as in the [rarity law](https://github.com/eliottcassidy2000/math/blob/d192c7dec7dbfeed3df309f19ae23847ad55c0a1/research/littlewood-gilbreath-growing-wheel-repair-count-law.md). Let C_e>0 be the singleton survival constant. For a nonempty subset S of offsets let d(S) be the density of primes splitting at least one F+e with e in S. This is just the fraction of unit residue classes modulo a common conductor of the corresponding discriminant characters where at least one of those characters is +1, hence d(S)≥1/2. Set
```
c_* = min_(nonempty S⊆E) d(S)/sum_(e∈S) C_e.
```
For each fixed 0<c<c_* and every sufficiently large z, there is a translate of floor(c z) consecutive indices such that every index and every offset is vetoed by some included prime ≤z.

## Patching the surviving marks

Set y=z/log z and H=floor(cz). Choose the origin uniformly mod the wheel through y. A *marked obligation* is a pair (h,e) with 1≤h≤H for which F(origin+h)+e survives that smaller wheel. For each color e the number N_e has mean (1+o(1))H C_e/log y and relative variance o(1). The variance follows from the two-name version of the spacing proof: the mean normalized two-name survivor ratio over h_1≠h_2 tends to one by averaging primes ≤c_0 log H exactly, and exceptional larger primes divide the polynomial resultant of size H^O(1). This argument uses only y≥c_0 log H, not the Poisson relationship H≈log y. Since the mean tends to infinity here, the diagonal term is negligible. With probability tending to one all colors therefore satisfy
```
N_e = (c C_e + o(1)) z/log z.
```
Fix one successful origin residue on the small wheel.

A large included prime y<p≤z can be assigned to any obligation of a color for which it splits. The prime number theorem in the fixed discriminant residue classes gives (d(S)+o(1)) z/log z such large primes for the union of any fixed nonempty group S of colors. There are only finitely many subsets S. The strict choice of c ensures every union of color classes has more eligible primes than obligations. A subset of obligations has the same neighboring prime set as its represented colors and no more obligations than the union of those color classes. Thus Hall's condition produces an injection from all surviving marks to large primes.

If p is assigned to (h,e), choose the origin mod p so that origin+h equals one root of F+e. Since p is used only once this creates no collision of requirements at that prime. CRT extends the small-wheel origin simultaneously at all assigned primes, and the unused primes can only veto more marks. The resulting H-position interval has no repairable index.

In the palette F=X²+1, E={0,1}, the characters of discriminants −4 and −8 are distinct and have simultaneous splitting density 1/4, so c_* is the minimum of 1/(2C_0), 1/(2C_1), and 3/[4(C_0+C_1)]. If all colors have the same character the Hall limit for this construction is simply 1/[2 sum_e C_e]. These constants are a guaranteed lower bound for the largest gap of the wheel, not a claim of sharpness. A prime assigned to one obligation may annihilate other marks too; exploiting those extra roots might improve the construction.
