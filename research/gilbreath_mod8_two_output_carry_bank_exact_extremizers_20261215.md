# The exact best and second-best two-output carry banks modulo 8

At dyadic Gilbreath depth N=2^k, k≥2, two **adjacent** starts uniquely minimize both the mod-8 named correction address count and its formal bit count, up to translation. A gap of **two** uniquely gives second place in both. Compared with adjacency, this gap costs
```
new mod-8 addresses = (5 + 3^(k−2))/2,
new mod-8 correction bits = (7 + 3^(k−2))/2.
```
At depth 32 the minimum bit counts are 832 at gap one and 849 at gap two. This closes the two-output part of the narrow-strip, intermediate-precision question left by the [mod-4 interval theorem](https://github.com/eliottcassidy2000/math/blob/e1824508aab3b11f65c3f27ab981d95ac7c295ef/research/nemenyi_gilbreath_consecutive_outputs_uniquely_minimize_mod4_carry_bank_20261215.md). It does not prove the many-output version or anything about distribution of signs.

## The exact overlap recurrences

Take S_b(u) to be the Pascal positions with ≤b binary borrows at row u. Use the following overlaps summed for 0≤u<2^k:
```
U_k(d) = Σ_u |S_0(u) ∩ (S_0(u)+d)|,
J_k(d) = Σ_u |S_1(u) ∩ (S_1(u)+d)|,
K_k(d) = Σ_u |S_1(u) ∩ (S_0(u)+d)|.
```
Each is even as a function of d because both masks are symmetric under j↦u−j at each row. All vanish past the last row span. For the two starts 0,d the mod-8 address count is 2J_k(0)−J_k(d), and the formal bit count is that plus 2U_k(0)−U_k(d), by the [one-borrow bit-cost theorem](https://github.com/eliottcassidy2000/math/blob/374836938ecc537892a7c99af62d17010808ef14/research/gilbreath_dyadic_mod8_shared_row_one_borrow_20261215.md).

For k≥2 and h≥0 the new exact recurrences are
```
J_k(2h)   = 3 J_(k−1)(h) + [h even] U_(k−2)(h/2),
J_k(2h+1) = J_(k−1)(h) + J_(k−1)(h+1)
                      + 2 K_(k−2)(floor((h+1)/2)).
```
In an odd row u=2v+1, both parities of positions are copies of S_1(v), because the low target bit is one. In an even row u=2v, the even positions are 2S_1(v). An odd position survives precisely when v=2w+1 and that position is 4t+1 with t∈S_0(w): the low position bit starts a borrow, the next row bit must clear it, and the remaining subtraction is borrow-free. Thus on rows 4w+2 the mixed-parity comparisons at gap 4s+1 contribute two copies of K_(k−2)(s), while those at gap 4s+3 contribute two copies of K_(k−2)(s+1). This follows by comparing the lone odd class 4t+1 with the two even classes 4l,4l+2, l∈S_1(w), and using the stated reflection symmetry. For an even gap, the odd–odd contribution exists only at gap divisible by four and then reads U. All other same-parity contributions give the three J copies. The mod-4 recurrences are U_k(2h)=3U_(k−1)(h), U_k(2h+1)=U_(k−1)(h)+U_(k−1)(h+1), as in the [earlier two-output overlap](https://github.com/eliottcassidy2000/math/blob/36475cab44cd11c0de184b8786861f671b634b66/research/weil_gilbreath_mod4_dyadic_stride_and_pair_carry_banks_20261215.md).

## Strict best and second place

K_k(0)=U_k(0)=3^k, and for d>0, K_k(d)<3^k: each summand is at most |S_0(u)|, and the row u=0 gives strict loss. The recurrences imply, for n≥1,
```
A_n := J_n(0) = 3^n+(n−1)3^(n−2),
L_n := J_n(0)−2J_n(1) = (5−3^n)/2.
```
Indeed A_n=3A_(n−1)+3^(n−2) for n≥2 and A_1=3, and L_n=L_(n−1)−3^(n−1) with L_1=1. Thus writing γ_k=J_k(1)−J_k(2) gives
```
γ_k = L_(k−1)+2·3^(k−2) = (5+3^(k−2))/2 > 0.
```

Induct from k=2, when J_2(d) for d=0,1,2,3 is 10,6,3,1. For even d≥4 and k≥3 the induction hypothesis and mod-4 maximum U_(k−2)(1)=(3^(k−2)−1)/2 give
```
J_k(d) ≤ 3J_(k−1)(2)+U_(k−2)(1) = J_k(2)−8.
```
For odd d≥3, the two J terms in its recurrence each have a positive smaller-scale gap and are thus at most J_(k−1)(1). The K term is strictly smaller than at d=1, so
```
J_k(1)−J_k(d) > J_(k−1)(0)−J_(k−1)(1) ≥ γ_k.
```
The last inequality follows by putting n=k−1≥2: the difference between its two sides is (3^(n−1)−5)/4+(n−1)3^(n−2)/2, zero at n=2 and positive thereafter. This gives the strict ranking at both places for J. The mod-4 recurrence gives the same top two ranks for U by induction: for odd d≥3 use 2U_(k−1)(1)<3U_(k−1)(1), for even d≥4 use its smaller-scale strict maximum at one. Also U_k(1)−U_k(2)=1 for k≥2. Hence adding the U layer preserves both ranks and adds one to the exact gap.

## Archive and replay

- [Guarded computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) keeps the physical comparison marks and dependency sites separate. Here a cross-mask overlap in the quarter residue classes cannot be reconstructed by taking only the autocorrelation of the zero-borrow mask.
- [March Krawtchouk/tiling correlation audit](https://github.com/eliottcassidy2000/math/commit/42db801415249170d6d1f5a8c6b90b0d597f7440) prompted comparing named masks rather than their unary weights. No probabilistic correlation conclusion is used.
- [June tournament even-run second moment](https://github.com/eliottcassidy2000/math/commit/5726967785b8358c95b6552b6c9834ec04725d22) shows a parity filter can retain just the useful overlap marks. Here Pascal subtraction, not pair-of-path cancellation, decides those marks.
- [November packing/Hadamard autocorrelation audit](https://github.com/eliottcassidy2000/math/commit/2515fa06919caec2e7bf1d2bdc38fc532af15568) motivated checking mixed cross-correlation independently from same-mask overlap. No packing inequality substitutes for the induction above.

Exact replay checked all 508 (depth exponent, gap) cases for k=2,…,8 and 0≤d<2^k. Pascal entries were generated by adjacent sums mod 4 and the three overlaps counted by independent position enumeration, then checked against the recurrence, strict rankings and closed first gap.

**Next test:** a three-start strip introduces a triple intersection in addition to pair overlaps; the result here does not imply its optimizer. The [actual-prime composite-exit existence result](https://github.com/eliottcassidy2000/math/commit/c0551c870b3ceaae75785afd27e797826bd75920) controls some physical collateral panels, whereas these overlap bounds only choose where to read. No transfer to the prime-2 wall has been established.
