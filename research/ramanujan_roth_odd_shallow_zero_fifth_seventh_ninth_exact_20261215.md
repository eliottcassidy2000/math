# Exact 2-adic counts for five, seven, and nine vanishing odd-slip moments

The [fourth-order shallow cancellation result](https://github.com/eliottcassidy2000/math/blob/aa3b2841b990e7d0ba0d4b653d17bf2ec0a2629b/research/roth_four_actual_shallow_moments_sharp_128_without_deeper_tape_20261215.md) treats actual normalized odd slips and no deeper tape. The same model has exact positive count sets for vanishing of the first *five*, *seven*, and *nine* power sums:

    order 5:  256 ℕ₊;
    order 7:  2,048 ℕ₊;
    order 9:  65,536 ℕ₊.

All variables are odd 2-adic integers, or ordinary odd integers read to any fixed finite precision by truncation. Exact zero sums of even powers over ordinary integers are not claimed. These are not effective Roth terminal counts.

## One general lower-bound mechanism

Suppose N odd values x_i have Σ_i x_i^j=0 for 1≤j≤k. Put z_i=(x_i−1)/2. For every polynomial of degree at most k, the first k zero moments imply that summing its values on the z_i gives N times its value at −1/2. Apply this to the integer-valued polynomial binom(z,k), which takes 2-adic integral values by continuity from ordinary integers. Then

    Σ_i binom(z_i,k) = N binom(−1/2,k)
                    = N (−1)^k (2k−1)!! / (2^k k!).

Thus 2^(k+v₂(k!)) divides N. The exponent is 8 at k=5, 11 at k=7, and 16 at k=9. This is the same finite-difference mechanism as the four consecutive factors at order four, with no assumptions about how slips are paired.

## Realizing the lower bounds by square pullback

For k=2r+1, choose M=N/2 values T_i and take one odd pair (+x_i,−x_i) for each, with x_i²=1+8T_i. Every 1+8T_i is a square in Z₂. This also follows by writing x_i=1+4u, where u+2u²=T_i has a unique 2-adic solution by its odd derivative and bijective reduction mod 2. All odd moments vanish automatically; the first r even moments vanish exactly iff
    
    Σ_i T_i^j = M (−1/8)^j,   1≤j≤r.

- **Order five.** At M=128, the targets are (−16,2). Take the two nonzero candidates T=−8±√(−63); their sum is −16 and square sum is 2. The square root exists because −63≡1 mod8. Pad with 126 zeros.
- **Order seven.** At M=1,024 the targets are (−128,16,−2), of common parity. The [sharp cubic moment basis](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md) needs nine values; pad the packet with zeros.
- **Order nine.** At M=32,768 the targets are (−4096,512,−64,8). They have common parity in the first three slots and fourth residue W+2(U−Z) mod8. The [full four-moment lift](https://github.com/eliottcassidy2000/math/blob/dfe476e5e627bc3343c44ef9a674c713d4e376e2/research/ramanujan_roth_four_full_dyadic_moments_sharp_twenty_five_20261215.md) supplies them on 25 values; pad with zeros.

Concatenating a zero packet proves sufficiency at every positive multiple. At **even** order 2r this same pairing can cost a factor two more than the lower bound: for instance at order six and N=1,024 the paired target would be (−64,8,−1), violating common parity. This rules out the paired route at that count, not all unpaired packets. An unpaired realization is a genuine next test.

## Archive transfer

The [nine-point moment basis atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/a27cb05ead0953529ffc8da2b42e06c38c7b9acc) is used as a construction, not merely a count: a square pullback converts paired odd slips to unconstrained moment targets. The [marked Hermite translation](https://github.com/eliottcassidy2000/translations/blob/9c4e9c73211b85a1acdc8a00aaa31c17f53b47d5/absolute-shtuka/heraclitus_split_budget_to_hermite_puncture_20261215.md) and [absolute-shtuka docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka) distinguish choosing controls from admitting them in a released operator space. This note says nothing about the latter.

## Uniform extension: the lower bound is sharp at every odd order

The small-order moment bases above are not essential. A coarse uniform basis for arbitrary order, cheap enough for the paired construction, gives **every** odd k=2r+1: the exact positive counts are 2^(k+v₂(k!))ℕ₊.

Here is the required general moment lemma. Let r≥1 and prescribe r power sums over Q₂ such that the corresponding r sums of binom(x,j), 1≤j≤r, are all 2-adic integers. Put

    δ = v₂((r−1)!) + floor(log₂ r),    L = 2^(2δ+1).

For any M≥rL, the targets can be realized on M values in Z₂. To see this, first match the r binomial sums modulo L with a packet using the residues 1,…,r and zeros. The coefficient matrix indexed by j,i=1,…,r, with entries binom(i,j), is triangular with diagonal 1. Its solution gives multiplicities mod L, so choose each in 1,…,L to ensure each of the r marks exists. Pad to M with zeros.

For derivative control use the rational polynomials
    
    A_j(x) = ∫_0^x binom(u,j−1) du  (1≤j≤r).
    
Their ordinary coefficients have denominators dividing (r−1)!·lcm(1,…,r), and the same bound holds when expressing them in the binomial basis, because conversion of each monomial to binomial polynomials has integer entries. Thus the discrepancy of their sums is divisible by 2^(δ+1). Move one marked input at each i=1,…,r by 2^(δ+1)u_i. Divide the changes of the A_j sums by 2^(δ+1). All higher-order terms have integral coefficients divisible by 2: the scale left after division is at least 2^(δ+1) while the common denominator has valuation at most δ. The linear matrix is binom(i,j−1); it has determinant 1 by the Vandermonde formula on r consecutive values. Both the normalized polynomial function mod 2 and its derivative are therefore invertible. Solve the normalized target by Hensel. Matching the A_j sums is equivalent to matching the power sums by triangularity over Q₂. The lemma proves existence without claiming a minimal moment-basis width.

Apply this to the paired target M(−1/8)^j with M=2^(3r+v₂(r!)). Its binomial sums are M·binom(−1/8,j), integral because the denominator has valuation 3j+v₂(j!). The size condition M≥rL holds for all r: for r=1 it is immediate, and for r≥2 put b=floor(log₂ r); using v₂((r−1)!)≤r−2 and log₂r<b+1, the exponent difference is at least 2r−3b≥0. Hence pair the square roots of 1+8T_i as before. The resulting count is N=2M, and 3r+v₂(r!)+1=k+v₂(k!) for odd k. At k=1 simply pair +1 and −1. The even-order problem is not settled by this lemma.
