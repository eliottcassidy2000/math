# All optimal pooled-bit coefficients for the isolated 3,977 flip

[Weil's full-cap pooled bit](https://github.com/eliottcassidy2000/math/blob/f34f4b61a01f23f981fd68e59f660f1071da2c2f/research/weil-gilbreath-3977-minimal-pooled-bit-through-full-cap.md) gives one choice of weights on three binomial moments. The full congruence class of choices is short. Work at the actual site residues mod M=1,155, with the thirteen eight-gap blocks forced by the isolated normalized-apex flip, and blockwise moments through degree three fixed. Let C_d use the tail-relative positions 8j+i, and write all moment differences below in units of M.

* At the full cap 8,192, for degree at most six and modulus 16, **exactly 32** triples mod 16 force the difference 8:
  `x odd, y = -2x mod 8, z = 4 mod 8`
  on x C₄ + y C₅ + z C₆.
* At cap 4M, for degree at most six and modulus 4, **exactly 16** triples mod 4 force the difference 2: x is arbitrary and y,z are both odd.
* At the full cap, if degree seven is allowed, modulus **2** suffices: C₇ alone always flips. No degree-six read can do this because each of the three lower moments is even on the full difference set. This exposes a precision-versus-degree trade, not a stronger adjacency result.

## Congruence calculation

At full cap the local unsigned list from Weil is
```
(-20,-30,-16), (-16,-24,-14), (-12,-14,-6), (-12,-22,-14),
(-8,-12,-6), (-4,-6,-4), (0,4,4).
```
Each listed triple is independently available at every block, with either sign. To force a constant total, the contributions within each block must be equal and invariant under sign. Thus each block has a fixed value in {0,8} mod 16. All local C₄ values are multiples of four and all local C₅ values even. Under translation by 8j the C₅ drift is 8j C₄ and the C₆ drift is 8j C₅+binom(8j,2) C₄, which vanish mod 16 regardless of weights. The thirteen blocks therefore have the same fixed value; it must be 8.

The profile (-4,-6,-4) gives 2x+3y+2z≡4 mod 8, while (-8,-12,-6) gives 4x+6y+3z≡4 mod 8. Subtract twice the first to get z≡4 mod 8. The profile (0,4,4) gives y+z≡2 mod 4, hence y≡2 mod 4. The first equation now yields x odd and y≡−2x mod 8. Substitution checks every listed profile, giving 8·2·2=32 classes. At cap 4M only (-8,-12,-6) and (-4,-6,-4) occur up to sign. Mod 4 those yield 2z and 2y respectively, and the same translation argument applies. This gives 4·2·2=16 classes.

For the degree-seven alternative, Lucas's rule gives binom(8j+i,7) odd exactly at i=7. The raw difference at that coordinate is an odd multiple of M in every affected block by the parity support. Hence the pooled seventh difference divided by M is odd regardless of all other moments, signs or the cap. This also gives the elementary interpretation of this read: the XOR of the thirteen marked last-coordinate changes.

The degree-five limitation under the block-through-cubic promise is Weil's cited global witness, not a per-block dimension count. The smaller modulus applies to the single isolated flip, not general normalized-history recovery, a claim about 8,192-length prime gaps, or the original prime-2 wall.
