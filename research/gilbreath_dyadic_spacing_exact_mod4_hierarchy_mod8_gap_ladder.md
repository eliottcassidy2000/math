# Complete dyadic-gap ladder at mod 8, and the full power-first split at mod 4

The [all-precision comparison of gaps 1 and 2](https://github.com/eliottcassidy2000/math/blob/main/research/gilbreath-adjacent-beats-gap-two-all-dyadic-bit-precisions.md) and [two-state stride transfer](https://github.com/eliottcassidy2000/math/blob/ee836894b0782891987757c657e82000b0842e16/research/weil_gilbreath_dyadic_stride_all_precision_borrow_transfer_20261215.md) compare bit budgets, not the number of independent signs on an actual prime tape. The seminar's finite non-dyadic sweep reported that gap four costs 11 more bits than gap two at mod 8 for depth 1024. This difference is exact and independent of depth, and extends to the entire power-of-two ladder.

## Mod 8: the cost of doubling any dyadic gap

Let the depth be 2^(r+k), with k≥2. Compare starts separated by 2^r and 2^(r+1). For r≥1 the second costs exactly
```
3^(r−2) (r+32)
```
more correction bits at modulus 8. At r=1 this means 11. For r=0 the excess is (3^(k−2)+7)/2.

**Derivation.** Use the notation Q,H,W,V of the adjacent-versus-gap-two proof, where W and V use weight z^v₂(u+1) and omit the last row. Write D_k for ordinary shared-overlap histogram at gap one minus gap two, and E_k for the same weighted difference. Splitting the next dyadic sum into even and odd rows gives
```
E_(k+1)=3zW_k−H_k−2zV_k .
```
Indeed the even rows contribute 2zW−H−zV; odd rows with the last omitted contribute z(W−V). At k≥2, the constant term is [z⁰]E_k=−(3^(k−1)−1)/2, since the ordinary adjacent zero-borrow overlap in the previous stage is (3^(k−1)−1)/2. The ordinary generating function for D gives [z⁰]D_k=1 and [z¹]D_k=(3^(k−2)+3)/2.

The stride transfer gives total shared difference L_r^0 D_k+L_r^1 E_k, where the low block has [z⁰]L_r^0=3^r, [z¹]L_r^0=(r−1)3^(r−2) for r≥1 (zero at r=1), [z⁰]L_r^1=0 and [z¹]L_r^1=3^(r−1). The single borrow either returns to zero at the very next bit (r−1 positions) or stays out at the last bit (one position). Apply the mod-8 bit prices 2 and 1 to the constant and linear terms. The depth-dependent terms cancel exactly:
```
3^r (2+(3^(k−2)+3)/2)
+ (r−1)3^(r−2)
− 3^(r−1)(3^(k−1)−1)/2
= 3^(r−2)(r+32).
```
At r=0 there is no weighted term, giving the separate formula. This proves the ordering at mod 8 among all dyadic gaps inside the bank, not against all non-dyadic gaps.

## Mod 4: every dyadic gap beats every non-dyadic gap

Let H_K(d) be the overlap at modulus 4 on depth 2^K. The [signed submask product](https://github.com/eliottcassidy2000/math/blob/36475cab44cd11c0de184b8786861f671b634b66/research/weil_gilbreath_mod4_dyadic_stride_and_pair_carry_banks_20261215.md) gives H_K(2e)=3H_(K−1)(e) and H_K(2e+1)=H_(K−1)(e)+H_(K−1)(e+1). Thus for r<K the powers have overlaps (3^K−3^r)/2, strictly decreasing with the gap. For every odd d≥3, the best possible pair in the smaller row is the unique maximum and runner-up, namely 1 and 2 (the K=2 base is direct). Hence H_K(d)≤3^(K−1)−2, attained only at d=3. A non-power with valuation r has overlap at most 3^(K−1)−2·3^r by the doubling recurrence, again below the smallest dyadic overlap 3^(K−1). Outside the overlap window the shared count is zero. Thus for modulus 4 the whole sequence 1,2,4,…,2^(K−1) comes before 3, and 3 is the best non-power.

Neither result bounds signs in the actual prime tape or proves the non-dyadic ordering at higher precision. The remaining concrete boundary is to compare a genuinely odd gap ≥3 (then its higher-bit strides) against the exact dyadic prices above, before summing higher borrow layers.
