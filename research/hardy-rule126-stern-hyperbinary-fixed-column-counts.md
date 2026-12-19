# Exact Stern counts in each dyadic block of the public Rule 126 orbit

The [Rule 126 domino factorization](https://github.com/eliottcassidy2000/math/blob/4f89d723af2c0f4973e2b7d87807706725ab80c0/research/rule126-domino-pascal-exact-single-seed-and-fixed-columns.md) proves aperiodicity and density zero at every stationary column in the fixed public single-cell orbit. It also gives an exact count in place of the logarithmic upper bound.

Let x≥0 be the distance from the origin and let L be a power of two with L>x. In the time block L,…,2L−1, index backward by d=2L−1−t. Column x is live exactly when
```text
0 ≤ d ≤ x   and   d & floor((x−d)/2) = 0.
```
Thus the full list of live offsets from the block's last row is **independent of L** once L>x. The number per block is S(x)+S(x+1), where S is Stern's diatomic sequence, S(0)=0, S(1)=1, S(2j)=S(j), S(2j+1)=S(j)+S(j+1). Consequently the exact leading coefficient of the live count up to time T is S(|x|)+S(|x|+1) times log₂ T, with a bounded error depending on the column. Columns 0, 1, 2 have respectively {0}, {0,1}, and {0,1,2} as their backward live offsets; column 3 has {0,2,3}.

## Proof

For t=L+s before the final row, the right domino lobe starts at L−1 and is a domino expansion of the Rule 90 row at time s. For x≥0 the left lobe cannot reach that column before the final row. Let y=x−(L−1) be the local coordinate. Domino expansion means y+s is either 2q or 2q+1 for some q with binom(s,q) odd. Since s=L−1−d, we have y+s=x−d. If d>x the position is outside the lobe. Otherwise q=floor((x−d)/2). The lower binary digits of s are the bitwise complement of d, so Pascal parity is exactly the disjoint-bit test above. At d=0 the formula includes the final solid reset row, even at the origin where the lobes overlap. Negative columns follow by reflection.

Write x=d+2q+ε with ε∈{0,1}. The disjoint set bits of d and q are exactly assignments of digit 0, 1, or 2 to each power of two, giving a hyperbinary representation of x−ε. The number c(n) of these representations obeys c(0)=1, c(−1)=0, c(2j+1)=c(j), and c(2j)=c(j)+c(j−1) for j≥1, by conditioning on the units digit. Hence c(n)=S(n+1) and the count c(x)+c(x−1) is S(x+1)+S(x). This is an exact carry distinction: x and x−1 contribute separately. The conjugate control Rule 129 has the complementary count in these blocks, via the cited time-one complement observation.

## Replay and scope

Updated Rule 126 directly by the Boolean OR of the three inputs XOR their Boolean AND, starting at the singleton. Through time 1023, 218,965 checked cells with 0≤x≤min(256,L−1) agreed with the disjoint-bit formula; 768 complete column/block counts agreed with the Stern recurrence. This is a public fixed-seed identity for Rule 126 and its color complement, not a claim about Rule 30.
