# Exact mixed borrow counts for three adjacent Pascal starts

For 0<=u<2^k let S_b(u) be the set of offsets j such that subtracting j from u in binary takes at most b borrows. For b=(b_0,b_1,b_2) in {0,1}^3 let T_b(k) sum the number of j with j+i in S_(b_i)(u) for all three i. This counts named positions in the formal mod-4/mod-8 correction bank, not signed corrections on actual primes.

Let U,K,J be the depth-k−1 two-start overlaps at gap 1, using respectively masks 00, 01 and 11, as in the [two-output proof](https://github.com/eliottcassidy2000/math/blob/2a5571/research/gilbreath_mod8_two_output_carry_bank_exact_extremizers_20261215.md) and [exact mixed ladder](https://github.com/eliottcassidy2000/math/blob/7bed523b9c69cbf6aece23bc1d3f02420ec38333/research/gilbreath_mixed_pascal_overlap_exact_power_ladder.md). For k>=2 the whole table is

    b:      000    001    010    011    100    101    110    111
    T_b:    2U     U+K    2U+R   2K+R   U+K    2K     2K+R   2J+R
    R = 3^(k−2).

In particular 011 and 101 have the same number of marked zero/one-borrow masks, but moving the zero-borrow mark from the outside to the middle costs exactly R joint addresses. This holds at every depth even when all the masks arise from one physical Pascal row.

**Odd rows.** In u=2v+1 both parity lanes duplicate row v. A consecutive triple collapses to a pair in v. For even j, j and j+1 project to the same offset and their allowed cap is the minimum of the two; for odd j the second and third offsets combine instead. This gives the U,K,J expressions in the table.

**Even rows.** No odd position of an even row can be zero-borrow. Its only one-borrow odd class occurs when u=4w+2; it is 4 S_0(w)+1. An odd j makes both outside offsets odd, but they differ by 2 and cannot both lie in that single residue class. For even j there is precisely one allowable triple per a in S_0(w): (4a,4a+1,4a+2). Its two outside positions use zero borrows. Therefore the even-row contribution is R precisely when the middle cap is one; sum |S_0(w)| over 2^(k−2) rows to obtain R.

At depth 32 there are 106 joint addresses with caps 101 and 133 with caps 011. Enumerating the exact borrows reproduces the entire table through k=7. The [finite depth-32 carry minimizers](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath_depth32_narrow_all_precision_exact_extremum_20261215.md) concern the total width-three cost with identical precision on each start; the displayed mixed count is a different measurement. It matters when only the middle start is available at reduced precision, for example when a middle marked sign is missing. It does not tell us where an actual prime-gap overflow lands.
