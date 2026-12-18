# A common-height seam is visible in a real sixth difference

The [sparse wheel repair](https://github.com/eliottcassidy2000/abstract-structures/blob/b2757382571ba123b9444776ea98c63d5dba24b3/abstract-concepts/gilbreath-splitting-prime-sparse-block-repair-obstruction.md#keeping-the-original-binary-phase-mask-and-height-difference) preserves the eight-bit phase mask and the difference Δ of the two height levels. It cannot hide a nonzero small **total** seam drift from the real row. This does not establish actual primality or rule out repairs that change the mask.

Let two adjacent blocks be U+Δ b_i and U+s+Δ b_i, i=0,…,7, with the same binary mask, odd XOR on both parity quartets, Δ>0, and |s|≤Δ. Let F_r be the sixth iterated absolute difference of the seven gaps beginning at phase r of the first block.

**Exact seam read.** At least one of r=2,7 gives F_r=Δ−|s| for every |s|≤Δ. The choice can be made using the mask alone: use r=2 if b_2,…,b_7 are nonconstant, otherwise use r=7. In contrast r=0,1 always give Δ. Thus the real row cannot stay identically Δ when s≠0, although its binary prediction in the periodic two-height chart is Δ at every phase. If the original tape already has drift a, use its repaired total s=a+2(z_(i+2)−2z_(i+1)+z_i) at the seam from block i to i+1; the formula measures its absolute size, not automatically its deviation from a.

## Proof

The windows at phases 2 and 7 each have six entries in one block and a single endpoint in the other. Reverse the window if needed and subtract the height offset of the six entries, so only the last endpoint moves by ±s. All other contributions in the absolute-difference triangle are 0 or Δ, because on these two levels the first difference and every subsequent difference implement XOR (after subtracting the common offset at depth zero). For s=0, Pascal row 6 modulo 2 has support {0,2,4,6}, so each of the marked windows gives Δ.

After the first stage the moving endpoint value v is either |s| or Δ±s (the latter nonnegative for |s|≤Δ). For the next five stages it is compared with the right-edge values of the **fixed** six-entry triangle at depths 1,…,5, each 0 or Δ. If v is in [0,Δ], these steps are identity or reflection on the interval. If v=Δ+|s| and there is at least one comparison with Δ, the first such comparison returns it to |s|, after which identity/reflection again applies. Since at s=0 the final value is Δ and the slope on each half-interval is ±1, in each of those cases the final value is exactly Δ−|s|. For the overshooting case, this also follows by comparing to the v=Δ reference at the first Δ comparison, then reflecting as needed.

Those five fixed values are all zero exactly when the six fixed bits are constant: the rightmost depth-j XOR includes its newly reached bit with coefficient one, so starting from the last bit, five zero boundary differences force all other bits to agree with it. The fixed masks for phases 2 and 7 are b_2,…,b_7 and b_0,…,b_5. They overlap and cannot both be constant without making the whole mask constant, contrary to odd parity. This proves the claimed mask-only selection.

This picks one actual local measurement that distinguishes a phase register from its real lift, using the same first-hit discipline as earlier Gilbreath wall work. It does not bound prime runs or solve Gilbreath's conjecture.
