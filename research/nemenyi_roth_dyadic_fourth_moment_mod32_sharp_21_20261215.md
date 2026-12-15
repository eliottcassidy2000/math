# Twenty-one entries are necessary and sufficient for the fourth moment modulo 32

Prescribe the first three power sums (Z,W,U) over Z₂ and the fourth power sum Q modulo 32. Call the request compatible if
    
    Z ≡ W ≡ U (mod 2),       Q ≡ 3[2(Z+U)−W] (mod 8).

These conditions are necessary. **Every compatible request is attained with 21 entries, and 20 do not suffice.** This sharpens the [17-entry threshold for the fourth moment modulo 16](https://github.com/eliottcassidy2000/math/blob/9b86c1915b7873e4249bef277194c19422b8461f/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md); the extra bit is not determined by the odd count alone.

## A fourth-bit invariant within a marked residue pattern

Write each entry as r_i+4k_i, r_i∈{0,1,2,3}. Let o count the odd entries, a count residue 2, and b count residue 3. Set t=a+b. The low first-three-moment label is
    
    Z ≡ o+2t (mod 4),
    W ≡ o+4a (mod 8),
    U ≡ o+2b (mod 4),
    W−2U ≡ −o+4t (mod 16).

For each odd base residue, adding 4k changes its fourth power by 16k modulo 32; for each even residue the fourth power is unchanged. At the base, fourth powers sum to o+16t modulo 32. Moreover the change of U divided by 4 has parity equal to the sum of k on odd entries, since its coefficient is 3r² modulo two and all higher terms are even. With U_ref=o+8a+26b, we obtain

    Q ≡ o + 16[t+(U−U_ref)/4] (mod 32).

This is valid for every realization, including patterns with fewer than three classes. For a nonsingular pattern compatible with the first three labels, this is also sufficient for Q: the [three-mark lift](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md) realizes the first three exact moments without changing the pattern, and the formula then forces this fourth bit. Modulo eight, the relation 2(r+r³)−r² equals 3 on odd r and 0 on even r; this proves the stated necessity from o≡Q mod 16.

## Upper bound: 21

Choose o≡Q mod 16 with 3≤o≤18. Those 16 integers cover all residues, and at 21 slots both parity groups have at least three positions. The first-three-moment equations fix t modulo four and the parities of a,b:
    
    t ≡ (W−2U+o)/4 (mod 4),
    a ≡ (W−o)/4 (mod 2),   b ≡ (U−o)/2 (mod 2).

Their consistency follows from compatibility, as in the [exact eight-slot and general occupancy construction](https://github.com/eliottcassidy2000/math/blob/7d15b6cd25d58cd497fce70f1ef239fe2333d8b0/research/nemenyi_roth_eight_slip_table_free_moment_seed_nine_universal_20261215.md). In the fourth-bit formula the 8a term drops after dividing by 4 and reducing modulo two. Switching b by two flips the requested bit, so it selects exactly one of the two b classes modulo four with the prescribed parity. Set a≡t−b mod four. The intervals 0≤a≤21−o and 0≤b≤o contain representatives of every residue modulo four. In the larger group choose a strictly interior count (it has at least 11 members), so at least three residues are occupied. The first-three lift and the fourth-bit invariant give the required packet.

## Lower bound: a named 20-entry obstruction

Ask for (Z,W,U,Q)=(2,14,0,2). This request passes compatibility. With 20 entries, Q modulo 16 forces o=2 or 18, and the other marks fix t≡0 modulo four and b odd.

- If o=2 the fourth bit forces b≡3 mod four. No such count fits 0≤b≤2.
- If o=18 the fourth bit forces b≡1 mod four, so a≡3 mod four. No such count fits 0≤a≤2.

This excludes even singular patterns. Any shorter packet could be padded with zeros to 20, so it also fails. Direct enumeration of the low labels found 510 of 512 compatible requests with nonsingular seeds at 20 slots and all 512 at 21; the proof does not rely on this census or on computing a higher-dimensional Hensel lift.

This is a sharp width for one additional **finite** precision request on a local dyadic moment bank. It does not permit another slip in the released Roth problem or set the threshold for exact control of the fourth moment.
