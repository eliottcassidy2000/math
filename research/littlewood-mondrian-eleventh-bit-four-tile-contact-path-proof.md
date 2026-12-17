# The Mondrian eleventh-bit veto is a seven-edge contact-path certificate

This gives a direct proof of the [four-tile mod-2048 contradiction](https://github.com/eliottcassidy2000/math/blob/211431ac07f1cd60ff1af36d1c3b4f3970787ee5/research/mondrian-24-eleventh-bit-four-tile-obstruction.md) using just contact paths and the surviving rival valuation word. No enumeration of the mod-1024 branches is needed. The [tenth-bit census](https://github.com/eliottcassidy2000/math/blob/0dabc027391af371ba01495eeee50b0b845f9cd2/research/mondrian-24-tenth-bit-coupling-and-positive-uniqueness.md) supplies that unique word; we do not replace its separate search. The coordinate subscripts below are the labels of contact lines in the published drawing; the *variables* at those labels can be any signed residue values with the prescribed terminal coordinates.

Let w_i and h_i be the width and normalized height differences, with valuations k_i and 8−k_i. Write x_i=w_i/2^k_i and y_i=h_i/2^(8−k_i) for their odd unit parts. Since an odd number is its own inverse modulo 8, the next area test is exactly
```
x_i y_i = 17325 = 5 mod 8    iff    y_i−x_i = 4 mod 8.
```
This is a linear congruence in the normalized edge units, not a new nonlinear lift.

Take the signed sum on tiles **14, −17, 18, 22**. The four right-hand sides sum to 8≡0. In the rival word these tiles have width valuations 3,4,3,4 and the complementary height valuations. Write X_l and Y_l for the two contact potentials. The widths satisfy w₁₄+w₁₈=w₂₂ along the right-end contact path. The heights telescope at the two shared contact lines (10450 and 12210). Hence the signed sum is exactly
```
D = (4 X_11088 − X_9408 − 3·16128)/16
    + (2 Y_6930 − Y_4818 − Y_7890)/32.
```

**Width path, four tiles.** Tile 1 gives X_768≡0 mod 256. Tiles 15 and 16 then give X_9408≡64 mod 128: the first change is divisible by 128, the second is 64 mod 128. Tile 17 gives X_11088−X_9408≡16 mod 32. Therefore 8 X_11088 and 2 X_9408 are both 128 mod 256; the width numerator doubled is zero mod 256, including the pinned width term.

**Height path, three tiles.** In the rival valuation word, normalized-height edges 13 and 11 are divisible by 256. They join Y_6930 to Y_4818 and Y_4818 to Y_3282, so all three agree mod 256. Tile 12 then gives Y_7890−Y_3282≡128 mod 256. The height numerator is therefore 128 mod 256.

Combining gives **D≡4 mod 8**, contrary to the required D≡0. The calculation depends only on the valuation word and boundary pins. In particular, no choice of normalized tenth-bit branch can repair it. The size of the signed stencil here is four area equations; four width and three height edges certify the two congruences. This is a fixed-contact modular obstruction, not a claim about other layouts, positivity, or the minimum tile count.
