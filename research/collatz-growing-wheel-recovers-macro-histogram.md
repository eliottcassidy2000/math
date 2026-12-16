# One growing wheel reads a nonbinary Collatz macro histogram

Extend the [single-count slope-one wheel](https://github.com/eliottcassidy2000/math/blob/60196101581b2ec02bb388914d1e614b5642eae2/research/collatz-growing-wheel-aggregates-hidden-gap-count-in-one-read.md). For any fixed alphabet size q>=2 and maximum H macros, there is a named family of equal-slope Collatz macros whose **entire q-symbol histogram** is recoverable from one ending residue of O(q log(H+1)) bits, with the starting boundary residue fixed. The order of the macros is not recovered. The family gives genuine finite integer paths on both rails with bounded final coefficient surplus and no coefficient contraction along the prescribed path. This is an aggregate read, different from one ternary digit per individual choice.

Let s=q−1, choose r>=1 with 9^r>H and 7 not dividing r, and set ell=sr+1. Use the same two odd-hop packets A=(1,3) and B=(2,2). Keep the final packet A in every macro. Split the preceding sr packets into s chunks of r each. Symbol 0 is all A; symbol j, for j=0,...,s−1 in the **nonzero** part of the alphabet, toggles exactly chunk j (left to right) to all B. Equivalently call the latter symbols j+1. Each nonzero symbol contributes exactly 2r broken gaps, and all macros have multiplier 9^ell/16^ell.

## One residue and an integer digit peeling

Work modulo Q=16^ell−9^ell, so the common multiplier disappears. Let R=9^r and S=16^r. Subtract the starting residue and the contribution of H all-A macros. The remaining receipt is a common unit times
```
E = sum_(j=0..s−1) c_j R^(s−1−j) S^j ,
```
where c_j counts symbol j+1. To see the coefficients, the switch in one chunk has its numerator multiplied by 16 for each earlier untouched packet and by 9 for each later packet, including the final common A. The common numerator factor is 18·rail_sign·G_r, where G_r=(16^r−9^r)/7, and the common denominator is 16^ell.

The common factor is invertible modulo Q. Indeed gcd(ell,r)=1, so the gcd of Q and 16^r−9^r is 7; but G_r is nonzero mod7 since G_r ≡r·2^(r−1). The other factors are units because Q is coprime to six. The normalized integer fits without wrap:
```
0 <= E <= H S^(s−1) < S^s < Q.
```
Here use sum c_j<=H<S and R<S. From E mod R read c_(s−1): its multiplier S^(s−1) is invertible and 0<=c_(s−1)<=H<R. Subtract its contribution and divide by R. Repeat to obtain all s counts; symbol 0 then follows from H. Thus the residue is not merely a weighted checksum with accidental collisions.

With fixed q, choosing the first permissible r above log_9 H makes the modulus O(q log(H+1)) bits. Any fixed positive fraction of nonzero symbols contributes linearly many broken gaps in the lag (r breaks per chunk and sr+1 packets per macro, q fixed). The common head of one-halving odd hops pays the entire coefficient deficit just as in the binary construction, and the dyadic word guard can be conjoined with a fixed starting boundary residue modulo Q by CRT. Nothing here says that one fixed start can realize arbitrary histograms infinitely often.

The [ternary suffix model](https://github.com/eliottcassidy2000/math/blob/595f032d0548a42157e6793d244cd3d45c1306a4/research/collatz-interior-ternary-checkpoints-exact-gap-bit-slots.md) packs positions by 3-adic valuation; this construction instead packs only counts by a slope-one quotient and ordinary mixed-radix peeling. [Guarded Fibonacci addresses](https://github.com/eliottcassidy2000/math/commit/a2091d94da3c06b1a62f2b3ef3fc401d05f146c6) suggest the distinct slots; [weighted split](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-phase-quotient/weighted-pair-orbit-integer-split.md) suggests the count-level compression; [the named return gcd](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/wedge-frieze-cycle-return-gcd-certification.md) governs whether the entire receipt survives reduction.
