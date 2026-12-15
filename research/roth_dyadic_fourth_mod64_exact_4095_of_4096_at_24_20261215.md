# Exactly 4,095 of 4,096 refined labels at length 24

The [unrestricted obstruction and 25-slot proof](https://github.com/eliottcassidy2000/math/blob/ad911b101c825bc7f9786986e44a80ec60a3f100/research/roth_unrestricted_dyadic_fourth_moment_sharp_25_20261215.md) can be sharpened to an exact one-label deficit, with the lower three moments exact and the fourth prescribed modulo 64. This extends the independent [unrestricted lower bound](https://github.com/eliottcassidy2000/math/commit/d9d6c1d5a64ca7bd21abd9d322d3e70c14ba5b55) and the [marked-chart coarse census](https://github.com/eliottcassidy2000/math/commit/1769413789feaac3c26a85180b1ba4873d053449).

Put R=2U−W and Q=V−2W. Coarse labels (Z mod 4, W mod 8, R mod 16, Q mod 32) are uniquely indexed by (N mod 16, a mod 4, b mod 4) with N the odd count, a=#2 mod 4 and b=#3 mod 4. Indeed, N is read from Q+2W mod 16, a from (Q+N)/8 mod 4, and a+b from (N−R)/4 mod 4. Conversely these give the coarse label by the seed formulas. Refining each modulus by one bit gives 256×16=4,096 compatible labels.

At length 24 every odd-count residue except 4 has a representative in [5,19], so both parity rails can be split for any count residues. At odd-count residue 4, the choices are N=4 and N=20. The first fails to have four colors iff b=0 mod 4; the second fails iff a+2=0 mod 4, where a was computed for N=4. Thus only the coarse label (N,a,b)=(4,2,0) needs a separate analysis.

## Four affine hyperplanes on the one coarse label

Use literal seed (N,a,b)=(4,2,0), with (Z,W,R,Q)=(8,12,28,12). Write the target refined bits in F₂ as
```
x=(Z−8)/4, y=(W−12)/8, z=(R−28)/16, t=(Q−12)/32.
```
Four seed families exhaust this coarse label. A group of length 4 is monochromatic when its count is 0 mod 4; increasing the count of the larger group by 4 does not alter the affine hyperplane below. The columns for moves of size 4, in colors 0,1,2,3, are respectively (1,0,1,1), (1,1,0,0), (1,0,0,0), (1,1,1,0).

- N=4, b=0: color 3 absent, realizable iff t=z.
- N=4, b=4: color 1 absent and the seed z-bit translated by one, realizable iff t=z+y+1.
- N=20, a=0: color 2 absent; the seed y- and t-bits translate together, realizable iff t=x+y.
- N=20, a=4: color 0 absent and the seed t-bit is zero, realizable iff t=0.

Each family has three distinct colors and the indicated hyperplane is exactly their rank-three image plus the seed. Their union misses precisely (x,y,z,t)=(1,1,0,1). For all covered labels, use those three coordinates for shifts of size 8 and higher to finish the first three moments exactly. Such shifts preserve Q mod 64 termwise, so they do not change the already fixed fourth residue once W is lifted.

Thus the one missing label may be represented by (Z,W,U,V)=(4,4,0,52). It is the same refined obstruction label as (12,20,40,84), because both have the same normalized residues. The two representatives are not independent obstructions. At length 25 an occupied four-color chart reaches the last label and the full fourth moment.

This is an exact local chart result. The [four-marked concept](https://github.com/eliottcassidy2000/abstract-structures/commit/19a294ee018081bb3fc51e7409e5e5ddca170d) concerns control versus observation; the [fixed-frame separation boundary](https://github.com/eliottcassidy2000/abstract-structures/commit/23cc0275940d27628e2cb42f27b03d9f89a3f801) concerns common charts; the [parity rectangle translation](https://github.com/eliottcassidy2000/translations/commit/dd92257df3f261a7644e894edd4fbd543b158b6d) and the [Witt docket](https://github.com/eliottcassidy2000/each-problem/commit/594adfc908b68424e69cac5e9e20a6d0b802b8fc) preserve marked comparisons. The [fixed-axis numeral cross-index](https://github.com/eliottcassidy2000/numerology/commit/7a45d58b0115828e8f755c6553392cbda6a86381) does not identify the distinct mechanisms.
