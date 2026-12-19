# A moving-window cutoff for all zero-background affine elementary rules

[The Rule 90 argument](https://github.com/eliottcassidy2000/math/blob/bf36bff4cd5a353479f63f81c0b168b5d89bf04d/research/rule90-arbitrary-window-pattern-universal-dyadic-cutoff.md) extends to all eight homogeneous linear elementary rules, in particular Rule 150. For seed diameter D and window length k, take B to be the least power of two strictly greater than D+k−1. This gives bounds 3B−1 for Rule 150, 2B−1 for Rule 90 and monomials, and 4B−1 for gap-one binomial rules. The bound concerns a moving spatial window, not a fixed observation site.

## Proof

Use a comoving polynomial coordinate, with seed polynomial P of degree D and rule polynomial F of degree ≤2. For a witness window ending at v, use the vector polynomial with components X^i P, 0≤i<k. Choose the least power of two **B>D+k−1**. Apply simultaneous Cartier sections: a time digit a and site digit b replace the vector polynomial Q by C_b(QF^a). Each step sends the degree bound d to floor(d/2)+1. After log₂ B digits all components have degree ≤2. The remaining pattern is a linear combination of the three degree columns with coefficients given by a contiguous length-three word from the impulse row F^q.

For F=1+X+X², all eight contiguous three-bit words already occur for q=0,1,2: at q=0 we have the zero and singleton words; q=1 adds 110,011,111; q=2 adds 101. For a binomial F, the (q=0,1) cases already cover every possible three-bit word: for gap 2 the only doubleton is 101; for gap 1 a contiguous 111 can also occur (q=3), whereas 101 can occur at q=2. Thus the correct uniform statement is the following formulation, obtained directly from the joint digits:

* If **B>D+k−1**, Rule 150 needs only rows **0..3B−1**.
* A gap-2 binomial, monomial, or zero rule needs only **0..2B−1**.
* For gap-1 binomials use **0..4B−1**: rows 0,1,2,3 of the impulse supply all eight words. A monomial scalar shift on F translates the high site and does not change the word analysis.

The high site can be translated freely to the occurrence of that word in these listed rows, leaving the low site digits unchanged. The carried low time digits also remain unchanged. An arbitrary pattern is a vector (not merely a simultaneous all-ones test), and the same reasoning includes it.


## Nonzero affine offsets: all sixteen affine rules

Choose B≥2 in addition to B>D+k−1. For local output equal to a linear rule plus a constant 1, write the row as its linear finite perturbation plus the spatially uniform bit b_t. The background evolves by b_(t+1)=F(1)b_t+1 and b_0=0. For odd tap count, b_t=t mod 2, and the digit compression preserves it because B is even. For two taps, b_t=1 for every t>0, so when compressing a positive witness it suffices to use a positive high time if needed. For gap two, high row 1 supplies every possible three-bit word already, including singleton words from its ends. For gap one, high rows 1,2,3 supply all eight, including the singleton words from their ends. The zero-tap rule is uniform after its first step. Thus the same bounds cover all sixteen affine elementary rules. A finite-radius comparator evaluated on the same initial seed and background can use the resulting moving-pattern cutoff to decide whether it ever diverges.