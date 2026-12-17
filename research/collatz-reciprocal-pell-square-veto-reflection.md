# One Pell reflection accounts for the two reciprocal square-drop vetoes

The [sharp mod-89 controls](https://github.com/eliottcassidy2000/math/blob/33455d9c53ec328112ce1f9786987ba6f3d89478/research/collatz-marked-pell-sharp-square-cutoffs-71-and-89.md) have an exact integer symmetry. Write
`S=7686054+1000639√59`, `T=1061200108674+138156486481√59`,
and `U=(530+69√59)^6`. Then **T=−U·conjugate(S)**, and conjugation sends U to U⁻¹ (the base unit has norm 1). For all integer exponents h,
```
T U^h = − conjugate(S U^(−1−h)).
```
If d denotes the coefficient of √59, negative conjugation keeps d exactly, not just modulo a prime, and the tested quantity is (290d²−65)/81. Every local square-read predicate on one ray at h is therefore literally the same predicate on the other ray at −1−h. For any period m the phase involution is h↦m−1−h. It transports a synchronized passing phase, a minimal veto bank, or a sharpness witness across the rays with no new exponent search. Positive exponents can be recovered modulo the joint period when necessary.

At primes 3, 11, 41, the first ray requires h≡13 mod15. Its mod-89 test excludes 13. The single reflection sends 13 to 1 mod15 and sends the excluded set to the excluded set of the opposite ray, so one proof gives both vetoes. It sends the benchmark 1501921095073 to −1501921095074; taken modulo the joint period of any smaller bank, this is another sharpness witness. This explanation uses the exact multiplication seam, not merely a coincidence of residue periods. It applies only to these reciprocal controls.

```js
const mul=([a,b],[x,y])=>[a*x+59n*b*y,a*y+b*x];
let U=[1n,0n];for(let i=0;i<6;i++)U=mul(U,[530n,69n]);
const S=[7686054n,1000639n],T=[1061200108674n,138156486481n];
if(String(mul(U,[-S[0],S[1]]))!==String(T))throw Error("reflection");
if(U[0]**2n-59n*U[1]**2n!==1n)throw Error("norm");
```