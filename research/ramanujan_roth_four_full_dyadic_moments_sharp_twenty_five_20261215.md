# Twenty-five is sharp for four full dyadic moments, already at Q mod 64

The unsigned local moment basis has a sharp three-step jump for a fourth read: [17 inputs at mod 16](https://github.com/eliottcassidy2000/math/blob/9b86c1915b7873e4249bef277194c19422b8461f/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md), [21 at mod 32](https://github.com/eliottcassidy2000/math/blob/6161a325a3ecb9e2d7eebf5ba6396d3c790df852/research/ramanujan_roth_fourth_moment_mod32_sharp_twenty_one_20261215.md), and **25 at mod 64 or at full precision**. [Shannon's four-marked chart](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md) supplies full upper bound, but failure of an all-four-residue chart does not itself prove that 24 is impossible. The unrestricted obstruction is the compatible target

    (Z,W,U,Q) = (4,4,0,52).

It already fails when only Q mod 64 is demanded. The ordinary compatibility conditions are common parity for Z,W,U and Q≡W+2(U−Z) mod 8. The obstruction follows by four elementary seed cases, not by assuming that the lifted packet must contain all four classes.

## Read the four occupancy-adjustment parities

For any mod-4 residue seed r_i, write z_i=r_i+4t_i. Normalize the desired changes from the seed by

    A=ΔZ/4,  B=ΔW/8,  C=(2ΔU−ΔW)/16,  D=(ΔQ−2ΔW)/32.

For one variable of residue r, the coefficients of t in the polynomial **values** mod 2, in order A,B,C,D, are

    r=0: (1,0,1,1),   r=1: (1,1,0,0),
    r=2: (1,0,0,0),   r=3: (1,1,1,0).

For example D=r(r²−1)t/2+(3r²−1)t²+8rt³+8t⁴. Reducing the polynomial *function* uses t²=t, which is not a Jacobian calculation. These four columns are independent. Consequently the inferred sums of correction bits in the four respective classes must be

    (D, B+C+D, A+B+D, C+D)  mod 2.

If a residue class is empty, its inferred bit is necessarily zero. This sees the obstruction even when no restrictions at all are placed on the four marks themselves.

## Why every 24-input packet for this target fails

Let n be the odd count, b the count of residue 2, and d the count of residue 3. Since Q fixes n modulo 16, n is either 4 or 20. The coupled seed congruences fix (b,d)≡(2,0) mod4 at n=4 and (0,2) mod4 at n=20. For a seed the four unnormalized coordinates Z,W,2U−W,Q−2W are

    (n+2b+2d, n+4b+8d, n+12b+44d, −n+8b+64d).

Changing b by 4 flips exactly the inferred bits in the **even** residue classes; changing d by 4 flips exactly the inferred bits in the **odd** residue classes. This is immediate upon taking A,B,C,D differences in the displayed seed formulas.

- At n=4 use representative b=2,d=0. Then (A,B,C,D)≡(1,1,0,1). The empty class 3 has inferred bit 1. The only other possible d is 4, making class 1 empty; its bit starts at 0 and flips to 1. Changes of b never affect either conclusion.
- At n=20 use representative b=0,d=2. Then (A,B,C,D)≡(1,0,1,0). The empty class 2 has inferred bit 1. The only other possible b is 4, making class 0 empty; its bit starts at 0 and flips to 1. Changes of d are harmless.

Thus no 24-input representation exists; any shorter packet would pad to 24 with zeros. The proof uses Z mod 8, W mod 16, 2U−W mod 32 and Q−2W mod 64 only. The complementary full lift at 25 follows by placing n in 5,…,20, choosing both occupancy counts in their interior intervals as required mod 4, and applying the four-marked chart. Thus the threshold stays 25 at *every* fourth precision at least 64.

## Local versus released

This answers the missing full-control lower bound left by the [marked-chart atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/19a294ee018081bb3fc51e7409e5e4e5ddca170d/abstract-concepts/four-marked-dyadic-moments-observation-versus-control.md): a finite matrix can force an impossible bit on an absent class, not just lose a unit determinant. As with the [outer divided-jet atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f520c5304bd99d2ab957ec6c452b1606902bb69b/abstract-concepts/divided-jet-composition-carry-and-outer-read.md), observing a dependent coefficient is different from controlling it. The eight actual shallow slips and the released terminal witness are not being replaced by 25 free inputs.

A finite replay with the four displayed precisions also enumerates 4,064 reachable labels at 22, 4,088 at 23, 4,095 at 24 and all 4,096 at 25. The analytic proof is independent of these counts.
