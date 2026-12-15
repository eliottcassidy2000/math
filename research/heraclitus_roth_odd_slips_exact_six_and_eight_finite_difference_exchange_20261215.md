# A signed finite-difference exchange attains the unrestricted sixth and eighth odd-slip cutoffs

In the no-deeper-tape model, all normalized slips are odd 2-adic integers. [The falling-factorial lower bound](https://github.com/eliottcassidy2000/math/blob/25edf17c40511dc954261fd6692401dc277e64b4/research/heraclitus_roth_actual_odd_five_moments_256_20261215.md) forces the count to be divisible by 2^(k+v₂(k!)) for cancellation through order k. Pairing signs cannot attain this when k is 6 or 8, but the **unrestricted minima are exactly 1,024 and 32,768**, respectively. Every positive multiple works by concatenation.

## The exchange

For even k, set x_i=1+2i for i=0,...,k. Give x_i signed multiplicity (−1)^i binom(k,i). This is the kth forward difference with step 2. Its sum against x^j vanishes for all j<k (including j=0), and equals 2^k k! at j=k. Thus it replaces a block of 2^(k−1) odd slips from odd i by the same number from even i, leaving every lower moment fixed. Crucially, embed the finite negative block in a paired seed *before* lifting; the exchange is then a replacement of available marks, not a tape with negative multiplicities.

### Six moments

Start with N=512 pairs (x,−x), x²=1+8t. Preassign the positive elements 3,7,11 with multiplicities 6,20,6 in distinct pairs; this embeds exactly the negative block for k=6. Their t-values are 1,6,15. Write T_j=sum t^j over the N pairs. Set the targets (T₁,T₂,T₃)=(-64,8,-46). These ensure P₂=P₄=0 and
```
P₆ = 1024(1+T₃) = −46080,
```
while the fifth, third and first vanish by pairing. Subtract the three moments of the 32 fixed preassigned t-inputs. The residual has common parity since every individual t has t≡t²≡t³ mod 2. The [nine-input three-moment theorem](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) fits that residual into nine of the remaining 480 pairs; all other t's are zero. For all such t there is an odd square root of 1+8t. Replace the preassigned positive odd-index x's by the even-index block of the finite difference. The sixth moment increases by 46080 and hence vanishes. No other moment through order five changes.

### Eight moments

Start with N=16,384 pairs; preassign the 128 positive odd-index entries of the step-two eighth difference. Prescribe (T₁,T₂,T₃,T₄)=(-2048,256,-32,-1256). The paired eighth moment is
```
P₈ = −32768 + 8192 T₄ = −10321920 = −2^8 · 8!,
```
and P₂,P₄,P₆ vanish. All four t-targets are divisible by 8. After subtracting the moments of the 128 preassigned t's, the residual still satisfies the two linear coarse conditions for a four-moment packet: common parity for the first three and T₄≡T₂−2(T₃−T₁) mod 8. To see that individual t-contributions obey the last condition, x⁴−x²+2x³−2x vanishes modulo 8 for each residue x modulo 8. These are also sufficient coarse conditions: [choose the mod-four occupation counts](https://github.com/eliottcassidy2000/math/blob/6297da4baef5e2f256fe4d14cce410e2d293e50b/research/heraclitus_roth_mixed_moment_six_slot_cutoff_20261215.md), then use [the full four-marked chart](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md) at width 25. Fill those 25 t-slots and pad with zeros. Applying the exchange adds precisely 10321920 and leaves the lower moments unchanged, giving the unrestricted minimum.

For completeness order two uses the same exchange at count eight. Preassign two x=3 among four pairs, with t-values 1,1. Choose the other two t-values -3,0 so that T₁=-1. The paired second moment is -8, and the exchange {3,3}→{1,5} adds 8 without changing the first moment. Order one uses a single pair; order three uses eight pairs with T₁=-1 and the rest unrestricted. Order four is the [previous 128-input theorem](https://github.com/eliottcassidy2000/math/blob/aa3b2841b990e7d0ba0d4b653d17bf2ec0a2629b/research/roth_four_actual_shallow_moments_sharp_128_without_deeper_tape_20261215.md).

Direct integer replay verified both sides of the moment identity at every order from zero through k for k=2,6,8, using the displayed paired targets and the signed binomial block.

Combined with [the fifth, seventh and ninth cutoffs](https://github.com/eliottcassidy2000/math/blob/05b342ee0ab6ed1d65f8cc0203fbfd7d7bf81869/research/ramanujan_roth_odd_shallow_zero_fifth_seventh_ninth_exact_20261215.md), the falling-factorial bound is therefore attained at every order through nine. The exchange exploits a cancellation identity while preserving an unsigned physical stock; it neither assumes that a signed evaluation equals a legal signed slip nor changes any released Roth cap.
