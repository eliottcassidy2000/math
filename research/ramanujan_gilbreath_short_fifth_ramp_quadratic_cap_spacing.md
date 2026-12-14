# Polynomial spacing of caps with a short fifth cold ramp

The [short-fifth-ramp construction](https://github.com/eliottcassidy2000/math/blob/fded85b465f1d9a02fb937dd53830dfb702474b8/research/ramanujan_gilbreath_short_fifth_ramp_breaks_double_cap.md) has 2B+1 exact step-two comparisons before a hot half-difference of 4, with cap B. Its first proof lifted the seed b=B/2=2036 by a Pell unit, giving exponentially spaced caps. Instead there is an explicit quadratic progression of admissible heights. Thus at least c√X distinct caps B≤X beat the double-cap line, and consecutive caps in this exhibited progression are O(√B) apart. The implied constants are fixed but large. This is stronger than sparsity of one Pell ray, not a new uniform error exponent or a result on consecutive primes.

Take M=product of primes p≤1024. The explicit heights are
```
b(k) = 2036 + 4561 M k + 29782 M² k²,  k=0,1,2,…
B(k) = 2 b(k).
```
Use the same cold strip (two unit-floor mountains, then ascend to gap 12), followed by gap 20.

## From a hyperbolic orbit to a shear

Use the seed Gaussian representation with both signs negative, y=−1093, z=−5654. It still satisfies y²+z²−8b²=−3. Set w=4b, u=y+z, v=y−z, A=w−u and C=w+u. Then AC−v²=6. The seed has A=14891 and v=4561. Holding A fixed, replace
```
v' = v + 2 A t,
C' = C + 4 v t + 4 A t².
```
This preserves AC−v² exactly. With t=2Mk, all of y',z',b' are integers congruent to the seed modulo M, and b' is the displayed quadratic. The small wheels are unchanged.

The new trap is that a sum of two squares can have an inert prime divisor when both coordinates vanish mod p. Do not infer that an arbitrary norm representation avoids those primes. If p divides y' and z', then u'=v'=0, whence A=C' modulo p and p divides **A²−6**. Here
```
14891²−6 = 5⁴ · 19 · 71 · 263.
```
All possible failures are therefore in the already-fixed small wheels. As in the seed proof, the other two opposed-center differences are proportional to 5 and 4b²+1; neither gives a large inert collision. The same four-chart [Weil estimate](https://pmc.ncbi.nlm.nih.gov/articles/PMC1079093/) exceeds six holes at p>1024, so the six extra offsets cannot fill the wheel. The exact obstruction to a seventh rising step mod 17 is unchanged.

## Operational dictionary

The earlier Pell move fixes one Gaussian coordinate and alters the height exponentially. The null-direction shear instead fixes a linear mark, alters the height quadratically, and confines all possible large-prime degeneracies to the prime support of its fixed mark A²−6. Compare the [signed-center atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/465b27686de6a130f88fd488e9bf475b74e473be/abstract-concepts/pell-norm-separation-of-opposed-quadratic-charts.md) and the [four-ramp orbit-count obstruction](https://github.com/eliottcassidy2000/abstract-structures/blob/9023fb9d68a12017a20c6aae3026d92a10438deb/cards/marked-ray-escape/gilbreath-four-ramp-all-norm-orbit-deficit.md). The distinction is between counting scaled positive norm marks and moving along an integral isotropic direction of a ternary form; neither is a descent construction or a proof of Gilbreath.
