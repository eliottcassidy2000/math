# Why the 1105 cube first goes dark at 3315

The [marked shell transport](../gauss_vitali_marked_shell_transport_20261208/README.md), [Gaussian box metagraph](../gauss_disk_two_metagraphs_20261208/README.md), and [5,11,15,33 ledger](../five_eleven_fifteen_thirtythree_synthesis_20261208/README.md) meet here. The underlying distinction is between keeping addresses, keeping realizability, and keeping absolute height. Multiplication can preserve the first and change the second.

## 1. An inert gate, not an accident of 1105

Fix a positive Gaussian norm D supported on split primes, and require the exponents of all those primes to be retained. Every compatible shell is a multiple of D. D is populated. The first different compatible multiple, 2D, is populated: multiplication by 1+i is a bijection from norm D to norm 2D, since even norm forces the two coordinates to have the same parity. The next, 3D, is empty: 3 divides the sum of two squares only if it divides both entries, which would force 9 to divide the sum. Thus for a source at D itself the closest compatible empty shell is exactly 3D. This is a theorem for such full-roster sources, not for arbitrary padded shells.

The entire vertical rail is even/odd: D·3^(2k) has exactly the original Gaussian points dilated by 3^k, with the same named prime transfers and angular order. D·3^(2k+1) has no points, but can carry the same *formal* transfer box. The corresponding tournament rail, whenever H=D is realized, behaves differently: an ordered triangle join multiplies H by 3 at every rung, not only every second. It fills 5→15 and 11→33 by adding a block, while Gaussian multiplication by the same integer shuts off 5→15; 11 itself was already empty. Over the Eisenstein integers 3 is ramified instead of inert, so it creates no such gate; the 5 and 11 axes are inert there. This is a local-character distinction, not an implication between the spectra.

For D=1105=5·13·17, the primitive wedge has four points and its conjugation fold is the named K4 from the prior note. It has 32 points unfolded. At 2210 it still has 32; at 3315 zero; at 9945=9·1105 it recovers all 32 by dilation. None of these statements requires D to be Carmichael, or the decimal notation.

## 2. The 4/3 law and an exact local surplus-to-deficit map

Let q be an odd inert Gaussian prime, and sample (x,y) with independent q-adic Haar coordinates. The norm valuation is v_q(x²+y²)=2 min(v_q(x),v_q(y)). Hence the mass of valuation 2k is (1−q^(-2))q^(-2k), and the mass of 2k+1 is zero. A *uniform scalar q-adic integer* instead has masses (1−q^(-1))q^(-j). The scalar masses at 2k and 2k+1 sum **exactly** to the Gaussian mass at 2k. There is no residual probability at this local gate. The relative boost of the real even shell is (q+1)/q, and a fraction 1/(q+1) of that even-shell mass must be sent to the missing odd sibling.

This can preserve the normalized unit, not merely the valuation. A primitive pair over F_q with any specified nonzero norm has q+1 possibilities by surjectivity of the field norm F_(q²)^*→F_q^*. At precision q^r each of these q+1 first digits lifts to exactly q^(r-1) representations of any prescribed norm unit: at each lift the derivative of x²+y² is a nonzero linear form and gives q possibilities. After removing the common q^k, choose one primitive first-digit pair for each norm class to receive the odd-shell mark. If tagged, output q times the norm; otherwise output the norm unchanged. The resulting scalar output has uniform q-adic law, including its unit on both branches. At q=3, the primitive four-way fiber is literal: for norm 1, the four pairs are (±1,0),(0,±1); for norm 2, they are (±1,±1). Tag (1,0) and (1,1) respectively. Three readings stay and one flows, giving **4/3**, a quarter of the mass shipped. This is a distinct derivation of 4/3, unrelated to the complexity exponent of matrix multiplication.

For comparison at a split prime p, the two conjugate coordinates are independent over Z_p, and v_p(norm) is their sum. The probability of valuation e is (e+1)(1−1/p)^2 p^(−e), with e+1 equally weighted side allocations. Thus the split prime 5 supplies a real routing coordinate; Gaussian-inert 11 behaves like the gate at 3, with a 12/11 excess of even-shell mass. This is a precise joint local reading of 3,5,11. Independent local identities at finitely many primes may be combined in the product of their Haar spaces. They do not count integers in a short real interval, force an integral matching at height D, or establish a bound for the Gauss circle error.

## 3. Two real ways 5, 11, 15, and 33 reappear

**Positional link.** 1105=11·100+5 and 3315=33·100+15. Tripling each chunk uses no carry between the chunks. On the [mod-40 signed clocks](../aliquot_reflection_six_golden_rails_20261206/README.md), 1105→3315 projects to 25→35, the other copy of 5→15, differing by the forgotten mod-40 offset 20 while the mod-20 readings agree. This is visible address arithmetic, not the reason 3315 is empty. There is a precise periodic limit to this reading: among 11·10^k+5 for k>=0, the ones divisible by 1105 are exactly k≡2 mod 48. The congruence at 5 is automatic for k>=1; at 13 and 17 the order of 10 is 6 and 16 respectively, and k=2 meets both. This tests divisibility only; it neither preserves exact exponents at every k nor promises a Gaussian representation at every such height.

**A changing-source link.** The two Carmichael numbers 561 and 1105 are 17·33 and 17·65. One is Gaussian-empty and one Gaussian-live. Both pass the completely different [Korselt test](https://math.dartmouth.edu/~carlp/PDF/paper95.pdf): 2,10,16 divide 560, and 4,12,16 divide 1104. Their jointly kept mark is 17, not the whole triple of primes. The arithmetic becomes especially tight after reflecting the source to the doubled scale:
\[
65=2\cdot33-1,\quad
2\cdot561=17\cdot66=1105+17,\quad
1105-561=544.
\]
The last number is the even leg of the earlier primitive triple (33,544,545), because 33=17²−16² and 544=2·17·16. This pair is the m=5,6 pair in 17(2^m+1). For all even m the factor 2^m+1 is a sum of two squares, and for m≡±1 mod 6 the odd case has v_3(2^m+1)=1 and is empty. Thus this *particular* output change from dark to live is part of a family, without asserting the family consists of Carmichael numbers. A separate classification, the level-3 Mathieu genus-zero theorem, singles out 5 and 11 but does not determine whether a norm shell exists.

## 4. The cost of forgetting just one label

Closest empty shells to 1105 when the displayed primes must keep exponent exactly one. The labels not listed are free, not forbidden. Ties are retained.

| Keep | Absolute distance | Closest deficit(s) |
|---|---:|---|
| none | 1 | 1104, 1106 |
| 5 | 5 | 1110 |
| 13 | 13 | 1092, 1118 |
| 17 | 17 | 1122 |
| 5,13 | 130 | 1235 |
| 5,17 | 85 | 1020, 1190 |
| 13,17 | 221 | 1326 |
| 5,13,17 | 2210 | 3315 |

This is an exact small spectrum, not just a monotone label count: keeping 5 and 17 costs less than keeping 5 and 13 despite 5·17>5·13. For the latter the neighboring cofactors of 17 are 16 and 18, both norms; 19 is the first admissible empty alternative. With only 17 kept, the nearby empty partner is exactly 2·561. The arithmetic value of the carried marks matters, but so does the **local admissibility of the cofactors**. This is the concrete analog of keeping a continuation in the Chan–Pak constructions while choosing a different physical source. The local 3-adic argument explains the missing mass and the table exhibits an exact mark release; neither proves Hardy-scale global cancellation.

Replay: node verify.cjs.
