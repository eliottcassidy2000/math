# A dyadic three-start carry defect that does not depend on the stride

The [adjacent triple table](https://github.com/eliottcassidy2000/math/blob/e3488928512d99f2cfd9a2fcdb88a2b8cadd424f/research/gilbreath_adjacent_triples_exact_mixed_borrow_counts.md) distinguishes cap word 011 from 101. Here 0 means demand zero binary subtraction borrows from the Pascal row, and 1 means allow at most one. For rows 0≤u<2^k, write T_b(k,s) for the number of (u,j) with all three offsets j,j+s,j+2s legal at their specified caps b. Then

    T_011(k,2^a) − T_101(k,2^a) = 3^(k−2),   0≤a≤k−2.

Indeed for *every* cap word containing a zero, the even-stride recurrence is

    T_b(k,2s) = 3 T_b(k−1,s).

The three offsets have the same parity. In an odd row, both parity lanes map to the identical smaller borrow problem with no initial borrow. In an even row the even lane gives the third copy. Its odd lane already takes a low borrow at all three sites and therefore violates the named zero cap regardless of the higher bits. This last exclusion is why the formula works even though the wider all-one mask has an extra contribution. Iterating gives 3^a times the adjacent defect at depth 2^(k−a), exactly balancing the shorter row census. For a≥k−1 the span does not fit and both counts are zero. All 28 nonempty-scale cases for k=2,…,8 were independently checked via popcount valuations.

One exact consequence for the difference of **union** budgets on the three starts: assigning the strict mask to a flank instead of the middle changes the union count by

    (J_k(2s)−K_k(2s)) − (J_k(s)−K_k(s)) + 3^(k−2),

where J is the one/one pair overlap and K the mixed pair overlap from the [two-output note](https://github.com/eliottcassidy2000/math/blob/2a5571/research/gilbreath_mod8_two_output_carry_bank_exact_extremizers_20261215.md). Singleton terms cancel; the short gaps pair the loose masks once for flank placement and never for middle placement; the long gap reverses this comparison. Add the exact triple term. This separates an effect in the joint intersection from any conclusion based only on summing pair overlaps. It is a formal carry-bank calculation, not an assertion about where an actual prime-gap failure lands.
