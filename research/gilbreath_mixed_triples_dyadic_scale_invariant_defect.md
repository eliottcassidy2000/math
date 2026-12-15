# A dyadic three-start carry defect that does not depend on the stride

The [adjacent triple table](https://github.com/eliottcassidy2000/math/blob/e3488928512d99f2cfd9a2fcdb88a2b8cadd424f/research/gilbreath_adjacent_triples_exact_mixed_borrow_counts.md) distinguishes cap word 011 from 101. Here 0 means demand zero binary subtraction borrows from the Pascal row, and 1 means allow at most one. For rows 0≤u<2^k, write T_b(k,s) for the number of (u,j) with all three offsets j,j+s,j+2s legal at their specified caps b. Then

    T_011(k,2^a) − T_101(k,2^a) = 3^(k−2),   0≤a≤k−2.

Indeed for *every* cap word containing a zero, the even-stride recurrence is

    T_b(k,2s) = 3 T_b(k−1,s).

The three offsets have the same parity. In an odd row, both parity lanes map to the identical smaller borrow problem with no initial borrow. In an even row the even lane gives the third copy. Its odd lane already takes a low borrow at all three sites and therefore violates the named zero cap regardless of the higher bits. This last exclusion is why the formula works even though the wider all-one mask has an extra contribution. Iterating gives 3^a times the adjacent defect at depth 2^(k−a), exactly balancing the shorter row census. For a≥k−1 the span does not fit and both counts are zero. All 28 nonempty-scale cases for k=2,…,8 were independently checked via popcount valuations.

One exact consequence for the difference of **union** budgets on the three starts: assigning the strict mask to a flank instead of the middle changes the union count by

    (J_k(2s)−K_k(2s)) − (J_k(s)−K_k(s)) + 3^(k−2),

where J is the one/one pair overlap and K the mixed pair overlap from the [two-output note](https://github.com/eliottcassidy2000/math/blob/2a5571/research/gilbreath_mod8_two_output_carry_bank_exact_extremizers_20261215.md). Singleton terms cancel; the short gaps pair the loose masks once for flank placement and never for middle placement; the long gap reverses this comparison. Add the exact triple term. This separates an effect in the joint intersection from any conclusion based only on summing pair overlaps. It is a formal carry-bank calculation, not an assertion about where an actual prime-gap failure lands.

## Closed union-cost comparison

Let E_k(a)=J_k(2^a)−K_k(2^a) and Δ(k,2^a) be the flank union minus the middle union. The pair-gap term is E_k(a+1)−E_k(a). At a=0 the first-gap formulas give −(3^(k−2)+1)/2, so Δ(k,1)=(3^(k−2)−1)/2. At a=1 the pair-gap term is −2: apply the even recurrence to both J terms (only the larger power gets U_(k−2)(1)), together with the first-gap result at depth k−1. For a≥2 the pair-gap term is three times its counterpart at (k−1,a−1) plus
```
U_(k−2)(2^(a−1))−U_(k−2)(2^(a−2)) = −3^(a−2).
```
This gives the exact formula
```
Δ(k,2^a) = 3^(k−2)−(a+5)3^(a−2),    1≤a≤k−2.
```
Here at a=1 the product is 6/3=2. At the largest nonempty stride 2^(k−2), the expression is (6−k)3^(k−4) for k≥3. Thus the maximal stride ties at k=6 and the middle mark costs more there when k≥7. At any other stride the sign is governed exactly by the displayed difference.  At k=7 the six union differences are 121, 241, 236, 219, 162, −27.

## What the all-loose triple restores

In contrast to the mixed cap words, the all-one-borrow-cap word 111 has a strictly positive extra channel for each scale above stride two. For 0≤a≤k−2,
```
T_111(k,2^a)=3^a T_111(k−a,1)
          +(a−1)3^(a−2)(3^(k−a−1)−1),   a≥2,
```
with the correction zero at a=0 and a=1. The three ordinary lanes obey the same scaling as before. In the exceptional odd lane of an even row, all three offsets must be 1 mod 4 and each must have zero further borrows after the low carry clears. At stride two this is impossible. For a≥2 it contributes T_000(k−2,2^(a−2))=3^(a−2)(3^(k−a−1)−1), by the zero-borrow scaling and adjacent table. Each step of recursion contributes the same amount after its scaling back to the original depth, giving the a−1 multiplier. Independent popcount enumeration matched all 36 valid pairs for k≤9. This identifies exactly the joint lane suppressed by any one strict mark; a mixed 011 count cannot use it as a substitute for the selected offset or the actual sign.
