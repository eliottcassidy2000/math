# Landing five, length 85: sharp ceiling 31, no single prime-power veto through 13121

The [landing-five certificate through 86](https://github.com/eliottcassidy2000/math/blob/c555a67a59a2ec3f92e32823201b5240490b5cb8/research/collatz-landing-five-excluded-through-86.md) displays its unique remaining length-85 tape and rejects it by the joint flags at 5 and 31. For that tape, **31 is the sharp prime ceiling** in the marked square-flag model. Furthermore **no single ordinary prime p through 13121 rejects it even with all p-power digits**. This explains why replacing one of those flag reads by a deeper lift cannot substitute for the joint test.

## The joint cutoff is sharp

Merge the original ternary, integrality and relaxed dyadic base classes as in the cited replay. For the prefix of primes 5,7,...,29, exact CRT leaves the following class counts:
```
p         5   7   11   13   17   19   23   29   31
survive   4   4    4   20   20   20  140   56    0
```
One exponent for the prefix through 29 is 14220008930943191375229419847064 modulo 15330522065466176639321411026944. At ceiling 31 the only veto pairs are (5,31) and (7,31). Thus two reads are necessary and sufficient there. The result transfers to every exact rung k≥7: these ordinary periods have 2-part at most 32, whereas the fixed rung map only refines the dyadic classes beyond their fixed 16 bits. The tape's own dyadic test passes at every rung, since its offset is odd and the normalized odd unit is 1 mod 8.

## The sole zero-only prime lifts

Read all primes 5≤p≤13121 against the same base, one prime at a time. Every prime except **127** has some strictly nonzero square residue on a compatible phase. A nonzero square unit lifts, so no power of one of those primes can reject the tape. At 127 the only possible residue flag is zero, on four compatible phases with e≡24 mod 128. This is where the [all-depth return-ball check](https://github.com/eliottcassidy2000/math/blob/94110e27712390abe8cd6b9e16047cc18077d5b7/research/collatz-pell-return-ball-exact-prime-power-square-screen.md) is needed.

Intersect these phases with the full ordinary period 128. On each compatible class the coordinates satisfy u≡80 and v≡78 mod 127, so both are units. The return increment has second-coordinate valuation exactly one (its representative modulo 127³ is 937641); the leading coefficient of the cleared square is a unit, congruent to 52 mod 127. Thus the exact cleared-square image in each class is 127 Z_127, a full ball. It contains squares of positive even valuation. In particular 127 is not a hidden prime-power veto. The full 2-part of the periods below this ceiling is also below the 16 fixed dyadic bits, so the same conclusion holds on each exact rung separately. Local witnesses at different primes need not agree; the joint contradiction remains.

## Replay

In the cited landing-five JS engine retain the setup before the file-reading driver. Use its published word to construct t, then run `const [F,A,B,ph]=v_classes(t), C=getJoint(ph)`. Build the prime bank over all primes from 5 to 13121. For each prime record whether any compatible row gives a nonzero square; the sole exception is the four zeros at 127. For successive primes through 31, form the full accepted exponent residues by evaluating the cleared square, and merge each such residue with the running rows using the existing `crtPair`, without dropping state between primes. For the four zero rows at 127 merge their base with e≡24 mod 128, then compute `v_pow(v_U,L,127n**3n)` at the resulting return modulus L. These checks only use this one published tape.

This distinguishes several obstructions: the [old length-67 tape](https://github.com/eliottcassidy2000/math/blob/fa9d1e019fa32a98724235ca877f1223413a9b98/research/collatz-three-tapes-first-lift-smaller-vetoes.md) admits a one-prime lift veto, but the length-85 tape needs a common phase across primes at this ceiling. The [shared Gilbreath cone](https://github.com/eliottcassidy2000/math/blob/3ef597c510837950f2734324bc508786f252a625/research/gilbreath-shared-mod3-mod5-top-cones-through-199999.md) has the corresponding separation: refining one wheel does not enforce agreement across two wheels. No new reverse-length exclusion follows from replaying this already excluded tape.
