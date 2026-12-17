# The terminal spill density with correlated carries

The [3n horizon theorem](https://github.com/eliottcassidy2000/math/blob/88e6c12158667d31aedb29c371ea0ed25f1c1f34/research/collatz-common-suffix-three-n-horizon-two-maximizing-words.md) has a terminal square check on the `(101)^n` cylinder. Its density is 1/6 for a fixed admissible carry. That value remains exact for an entire class of **seed-dependent** carries. Without regularity, the sharp conditional bounds are **5/32 to 7/32**. These statements concern the allowed 2-adic guard, not which carries or square joins occur for a fixed integral tape.

Write `Z=−15+2^(3n+2)t`. The marked fixed-rung disk makes t Haar-uniform. Put `u=3·9^(n−1)` and write the admissible carry as `y(t)=43+128f(t)`. The terminal square test is equivalent to the square test on
`W(t)=(x_(3n)+y(t))/4 = u t+9+32f(t)`,
using the terminal affine identity in the source. Division by 4 does not change 2-adic squarehood.

## Exact 1/6 without independence

If `v₂(f(t)−f(s)) ≥ v₂(t−s)−4` for all t,s, then the correction in W has strictly higher valuation than the first term in every difference. Consequently `v₂(W(t)−W(s))=v₂(t−s)`. It induces an injection, hence a bijection, on each finite quotient, so W is Haar-uniform. This includes any 1-Lipschitz f and any such bounded loss of the first four bits, not just a constant. The square measure in Z₂ is
`Σ_(j≥0) (1/8)·2^(−2j)=1/6`.

Equivalently a useful sufficient condition on the *unscaled* dependent carry is `v₂(y(t)−y(s)) ≥ v₂(t−s)+3`. This isolates the valuation comparison a carry-generating mechanism would have to satisfy before transferring the density.

## Sharp range allowing arbitrary correlation

Without any regularity, W mod32 remains the uniform residue `ut+9`. The only possible square residues mod32 are 0,1,4,9,16,17,25. All lifts of 1,9,17,25 are unit squares, and every lift of 4 has valuation 2 and odd part 1 mod8, so those five classes are forced passes. Classes 0 and 16 are genuinely optional:

- At 0 mod32 choose W=0 to pass or W=32 to fail.
- At 16 mod32 choose W=16 to pass or W=48 to fail.

In each class choose f(t)=(W−ut−9)/32 to realize that outcome while keeping y in its required class. These assignments, with f=0 on other classes, can even be continuous (piecewise affine on the clopen residue classes), so continuity alone does not imply 1/6. They need not be implementable by a prescribed suffix; they witness sharpness in the relaxed carry model.

For the total density of maximizing words at 3n, the clean `(011)^n` cylinder contributes `2^(−3n−1)`, while the second cylinder is four times as large before its terminal check. Thus the total ranges from **13/8 to 15/8** times `2^(−3n−1)` in the relaxed model, with **5/3** times that baseline under the valuation condition above.

The distinction is the same as the [fixed marked Pell disk](https://github.com/eliottcassidy2000/math/blob/dd221b71e1a1636e5723a316c6a7e9364279335e/research/littlewood-collatz-fixed-pair-penultimate-seam-all-four-genuine-seed-colors.md): a full seed disk by itself does not make a correlated read uniform. One needs the exact triangular valuation comparison or a separate argument about the carry.
