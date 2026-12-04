# Golden 105, triangular 210, and what the square packing really lifts

## The exact 105→210 bridge

T_14=105 and T_20=210. More generally put x=2n+1 and y=2m+1. Then
    T_m=2T_n iff y²−2x²=−1 iff (m,m+1,x) is a right triangle.
The triangle's area is T_m. Its Gaussian angle square, calculated by squaring its two leg coordinates as a complex number, is (y,4T_m,x²) up to signs and order. It has consecutive even leg and hypotenuse because x²−4T_m=1. Thus doubling a triangular number, finding a right triangle with consecutive legs, and squaring its angle into the consecutive-hypotenuse branch are three views of one Pell step.

The first three nondegenerate pairs are
    (T_n,T_m)=(3,6),        (3,4,5)       → (7,24,25)
    (105,210),             (20,21,29)    → (41,840,841)
    (3570,7140),           (119,120,169) → (239,28560,28561).
The positive Pell parameters (y,x) follow the unit 3+2√2; the recurrence generates the displayed examples starting with (1,1). The appearance of 239 is consistent with the previous [fourth Gaussian power and Ljunggren splice](../consecutive_pythagorean_leg_square_splice_20261204/README.md): (5,12,13) angle-doubles to (119,120,169), up to signs and order. These are angles on normalized Pythagorean circles, not multiplication of a Hamilton path count.

## 5 and 11 on the same 21-leg and packing seam

For a consecutive-leg triangle (2k,2k+1,c), keep its odd leg and take the consecutive-hypotenuse triangle. Its even leg is 4T_k and the even-leg/area ratio is k+1. At k=10 this gives
    55=T_10=F_5 L_5=5·11,
    (21,20,29) → (21,220,221),   220=4·55,   220/20=11,
    210 → 2310=11·210=lcm(55,210).
(The two area-210 triangles and the half-size 840 triangle are the [Diophantus family](../triple_15_112_113_20261201/ARITHMETIC.md).) In particular 210=4T_10−10; this difference of 10 is a figurate identity, not a claim about the number of holes in a packing.

A useful extra check on the four positive triangular–Fibonacci overlaps: for their triangular ranks k={1,2,6,10}, square the Gaussian pair (2k+1)+2ki. The resulting primitive triangles are
    T_k=1  → (5,12,13)
    T_k=3  → (9,40,41)
    T_k=21 → (25,312,313)
    T_k=55 → (41,840,841).
Only k=10 has an integer hypotenuse for the input legs (2k,2k+1), since their norm values are 13,41,313,841. The first three outputs are valid triples nonetheless. This is a check on the four ranks from [Luo Ming](https://fq.math.ca/Scanned/27-2/ming.pdf), not a proof of that classification.

## A sharp index repair, rather than a forced packing at 105 or 210

Use Q=[[0,1],[1,1]] and the [old packing chart](../golden_square_packing_index_55_20261203/README.md). Its index-5 lattice comes from Q^4−I, its index-11 lattice from Q^5−I, and the two meet at index 55. For integer centers the optimal axis-aligned square sides of these particular lattices are respectively 2,3,7. The index-55 lattice covers 49/55, with six unused unit-cell addresses; its quarter-turn gives the other index-55 invariant lattice.

If t²−t−1 is irreducible modulo a prime p and p divides the index of a Q-stable lattice L, the reduction of L modulo p is a proper Q-invariant subspace, necessarily zero. Thus L⊂pZ², and dividing by p removes p² from the index. Iteration shows that such a prime must appear to an even exponent. The polynomial is irreducible at 2,3,7. Consequently neither 105,210 nor 2310 is itself the index of a Q-stable lattice. The exact smallest invariant index divisible by each target, with an attaining lattice, is
    105  →   2205 = 21²·5      via 21 L_5
    210  →   8820 = 42²·5      via 42 L_5
    2310 →  97020 = 42²·55     via 42 L_55.
Here L_5 and L_55 are the two named lattice types by index (not the Lucas number L_5 in the earlier Fibonacci identity). Necessity is the inert-prime exponent test; sufficiency is the explicit scaling. At the last lift, square side 7 scales to 294 and its density stays 49/55. The minimal lift is not a packing at the original area, and the golden step is not a Euclidean isometry.

This makes clear why the [older golden tournament observer](../chanpak_55_105_golden_20261110/golden/NOTE.md) can have exactly 105 as its odd reset-prime support even when golden-invariant square packing rejects index 105. The tournament operator permits contraction at 3 and 7; the lattice operator forces those primes into paired dimensions. The golden phase has yet another role in the [older cyclotomic replay](../../../04-computation/experiments/bridges_105_20261018f.py): for roots r and −r^−1 with r of exact odd order 105 modulo an odd modulus, the other root has order 210. That is a phase doubling, not an index or an ordinary path count. In particular 210 cannot be such a count by parity.
