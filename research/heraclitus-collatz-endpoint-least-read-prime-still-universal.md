# An endpoint's first odd prime still allows free tournament programming

The [fixed-circle paper](https://github.com/eliottcassidy2000/math/blob/541e7485e971c96284bb5b7773638cd9f5ea5ef4/research/chord-fixed-circle-determinant-universality-and-fixed-prime-cap.md) asks what happens when a marked Collatz step selects the read prime before the determinant signs are evaluated. Here is an explicit selection rule that looks restrictive but still leaves universality as the marked step varies. It is not a conclusion about a rule that fixes the starting integer, the chord radius, or a full orbit.

Use a genuine positive odd step y=(3x+s)/2^a with x>y, x+y=k², and require that x itself have an odd predecessor on the same signed rail. The odd endpoints sum to 0 mod4, so exactly one endpoint is 3 mod4. Select **the least prime 3 mod4 dividing that endpoint**. Then the attainable read primes are exactly:

| rail | endpoint read | attainable primes | one exponent suffices |
|---|---|---|---|
| s=+1 | y | q≡7 (mod 12) | a=2 |
| s=−1 | x | q≡3 (mod 8), q≠3 | a=3 |

The endpoint identifications and the parity of a follow from the [signed square-step classification](https://github.com/eliottcassidy2000/math/blob/127db08eebb8f35ea43b02ed39850b813028b037/research/first-25-chord-cap-square-sum-signed-collatz-density.md): plus uses even a≥2, minus uses odd a≥3; reducing 3x±1 mod4 then identifies x. The table is about the least such prime, not merely an arbitrary prime divisor.

## Necessity and marked CRT sufficiency

Put D=2^a+3. On plus the selected endpoint satisfies Dy=3k²+1, so any candidate q|y forces −3 to be a square mod q, and q=3 is impossible. For q≡3 mod4 this says q≡7 mod12, even when q divides D. On minus the read endpoint satisfies Dx=2^a k²+1, so since a is odd a prime 3 mod4 dividing it must have (−2/q)=1, i.e. q≡3 mod8. The odd predecessor forces 3∤x, excluding 3.

Conversely take one candidate q and fix a=2 on plus, a=3 on minus. Thus D is the single prime 7 or 11, respectively. Write N(k)=3k²+1 on plus and N(k)=8k²+1 on minus for the read numerator. Impose k≡0 mod6. At D impose a root of N; both roots there are simple and either is valid. If q=D, set N(k)≡0 mod D² by its unique lift, giving q|N(k)/D. If q≠D, choose one of the nonroot lifts mod D², giving D∤N(k)/D, and choose a root of N mod q. At every prime p≡3 mod4 with p<q apart from D and 3, take k≡0 mod p, making the numerator 1. CRT joins these conditions. The smallest divisor is now q, not an uncontrolled smaller prime.

The integrality pin makes x,y whole; even k and odd D make both odd, so the indicated halving exponent is exact. They are positive with x>y at arbitrarily large k in that progression. Also x≡2 mod3 on both constructions with k≡0 mod6. An odd predecessor exists: choose b=1 on plus and b=2 on minus in (2^b x−s)/3. Both prescriptions give positive odd integers for large k. Concrete runs are 3963→5945→4459 (plus reads 7) and 23599→17699→6637 (minus reads 11); their two marked sums are 102² and 156².

## Consequence for the tournament test

Construct **one** integral circle with the private-prime determinant columns of the pinned universality paper, choosing all private primes other than 2 and 3. For each desired labelled tournament, fix the read prime's class q≡7 mod12 before programming the private-prime Legendre signs. The sign of 3 is thereby fixed and the sign of 2 can be prescribed by choosing the class mod8 compatibly; every other odd determinant prime is handled by CRT and reciprocity. The private columns give a solution for every desired sign pattern after accounting for the fixed signs. Dirichlet supplies infinitely many q in the chosen reduced class, avoiding the circle radius and all determinants. The first construction above then supplies an actual square-marked Collatz step whose *least endpoint prime* is that q. The prime is thus determined by the marked step before reading the arrows, but a freely chosen marked step can still program every labelled tournament on the same circle.

The same argument works on the minus rail after fixing q≡3 mod8 and, if necessary, its class mod3 away from 0; the 2 and 3 symbols can simply be treated as fixed contributions. The fixed-prime cap and [switching obstruction](https://github.com/eliottcassidy2000/math/blob/477e1eb57638f35574ce18e482648007daa113f2/research/heraclitus-fixed-prime-farey-circle-switching-and-frame-orbits.md) still apply to each individual prime. What does not constrain the unrestricted Chan–Pak problem is allowing the marked step to vary freely under this endpoint rule.
