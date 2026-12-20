# No fifth full same-turn traversal: the mod-five obstruction

The [prime-turn obstruction](https://github.com/eliottcassidy2000/math/blob/9104a0e9802630dcae64b2c593f961a7f42c98d9/research/gauss-gilbreath-fifth-traversal-prime-obstruction.md) says that all-prime admissibility of the five full same-turn arms at J≥3 would force J even and p=2J+3 prime with p≡7 or 23 mod 40. The remaining cases are impossible: the saturated wheel at 5 forces the incompatible J≡±1 mod 5.

Indeed J is then at least four. All five ranges in the source contain representatives for all square values of (2j+1)^2 mod 5. Even the two ranges beginning at j=1 contain 1,2,3, which give 4,0,4, and j=4, which gives 1. Use C=8J²+2 and E=8(J²−1). For a hole in the saturated arm support the five values z,C−z,z−E,C+E−z,z−2E must all lie in {2,3} mod 5.

* If J≡0 then E≡2. Already z and z−E cannot both lie in {2,3}.
* If J≡±2 then E≡4. The only possible pairing z,z−E in {2,3} is z=2, z−E=3. But z−2E≡4, a square.
* Thus J≡±1. This gives 2J+3≡1 or 0 mod 5, whereas 7 or 23 mod 40 gives 2 or 3 mod 5.

This rules out the entire fifth full same-turn chart, for every allowed cap and turn; no enumeration of turns is needed. It does not exclude shorter fifth prefixes or a different turn on the fifth arm. The [four-arm Pell construction](https://github.com/eliottcassidy2000/math/blob/f06877144cf526a993575342ee4f39ee9e556721/research/gauss-gilbreath-pell-four-traversal-admissible-ramp.md) is unaffected. The reusable mechanism is the [common marked comparison](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb): one variable J must satisfy both the large exceptional-prime test and the small saturated wheel, not two unrelated local feasibility questions.