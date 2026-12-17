# Balancing the CRT roots changes the Helly number from two to 27

[Fermat's full-bank torus](https://github.com/eliottcassidy2000/math/commit/a7fac048a36055720c40acf086733f837bc9bedf) has a two-way gluing test when no local modulus is 3. The same translates of a *subbank* defined by the two Chowla factor caps need not behave this way. Genuine factor caps can make every 26 of 27 translates meet while all 27 have empty intersection, with no prime 3 in the modulus. Below is the exact Hamming-slice law. It is a higher incidence obstruction, not a bound or a counterexample for the signed Chowla estimate.

## Exact slice theorem

Take k odd prime-power factors all at least 5; by a coordinate translation the full local root pairs can be written {0,1}. Keep just the roots having exactly r ones, a bank S_r. The Helly number of its translates in the CRT carrier is
- 2 for r=0 or k, and for k=2,r=1;
- 3 for r=1 or k−1 and k≥3;
- max(r,k−r)+2 for 2≤r≤k−2.

For any shift family whose *full* translates meet, record its shift pattern on the nonconstant coordinates C as binary rows. In each nonconstant column exactly two adjacent shift residues occur, so the common ambient root position there is unique, and the two row values record the actual two local root choices. In a constant column every row takes the same value, freely chosen. Write w_j for the number of ones in row j restricted to C. The slice intersection is empty unless the w_j are all equal, say w. If equal, the exact number of common roots is
```
binom(k−|C|, r−w),
```
with value zero if the lower index is outside [0,k−|C|]. This is the full-bank product formula with an exact remaining weight constraint.

Proof of the upper bound: if the full translates fail, some pair already fails by the full-bank CRT check. Otherwise apply the row formula. If two row weights differ, that pair already fails: coordinates constant on the pair contribute equal amounts to both weights, so their difference is still visible on the differing coordinates. If all weights agree but w>r, take one row, choose r+1 of its forced-one coordinates, and for each add a row of opposite sign there. That family has at most r+2 members and cannot meet. If the forced-zero count |C|−w exceeds k−r, the complementary argument gives at most k−r+2. For r=1 a forced-zero obstruction would require every nonconstant coordinate to be zero in every row, impossible; use the first bound only. The complementary case r=k−1 is symmetric. When k=2,r=1 the only pairwise-compatible row family with two varying coordinates and equal row weights has the row values 01 and 10 and is feasible. Singletons have Helly number two.

Sharpness: let e_j be the shift having one in coordinate j and zero elsewhere. For a family of t different +e_j, with t≥2, every row has one forced one and t−1 forced zeros. The first failure is t=k−r+2 when that number fits into k. Every proper subfamily meets. For the −e_j family the counts are exchanged, and the first failure is t=r+2 when that fits. These examples give every stated sharp higher case. In particular all subfamilies up to the previous threshold can be compatible and yet the full comparison fails on a purely nonternary modulus.

## The 27-way witness obeys the actual exponent caps

Take k=50 distinct odd primes all in [X^(ρ/50),2X^(ρ/50)] with 25/26<ρ<26/27 (for instance 1351/1404), and let q be their product. Such banks exist for large X by the prime number theorem. In root coordinates the two named factors are the prime products on the two complementary shores. With U=X^(1/2+η) for sufficiently small positive fixed η, the cap M≤U selects **exactly** the 25/25 split. In fact any 25-factor product has exponent ρ/2<1/2, whereas any 26-factor product has exponent 26ρ/50>1/2 with fixed margin. Constants from the factor-of-two prime interval are harmless. All 25/25 roots also pass the [curved eligibility inequalities](https://github.com/eliottcassidy2000/math/commit/1bbfd42e22bc804a1658957e83015b091bda8d01) with slack: the two large-side exponents are 16.5ρ<16 and 13.5ρ<13, and q is below the full modulus cutoff. No unbalanced root survives the cap. The smooth gates of the full-octave reader are therefore equal to one on the 25/25 slice and zero off it for large X. Distinct +e_j for j=1,...,27 now give the exact 27-fold failure. The 26-way intersections have one common root by the binomial formula. This blocks borrowing the full bank's pair or ternary test on the actual capped exponent model. It does not use the arithmetic Möbius values.

## Small exact replay and three archive trails

Exhaustively enumerating each binary row family for k=1,...,4 at every r checks 328,746 families and yields the rows [2,2], [2,2,2], [2,3,3,2], [2,3,4,3,2]. The exact count is an elementary row-family loop: compute C as bitwise OR XOR bitwise AND each time, then test all row popcounts on C and the common slack interval. Every full-bank-compatible family for local moduli at least five has this binary representation; incompatible pairs are already handled separately.

[The reset Rule 30 moving frame](https://github.com/eliottcassidy2000/math/commit/64de62881c760d2a1a15f423be2c5f8d584c1d87) imposes a suffix compatibility check whose order matters; here the state after each comparison consists of forced bits plus a global weight. [Hierarchical simplex-cuboid packing](https://github.com/eliottcassidy2000/math/commit/bbe85a3c46194625a73ae1b36114477746f6d8de) distinguishes a whole box from a simplex layer; here intersecting the cube with one layer changes the verification order. [Golomb linear-forest boundaries](https://github.com/eliottcassidy2000/math/commit/a33c5f4ca9287b8e3458fa6a2bdfa52f098b9889) separate local allowable differences from global realizability. These are analogies, not imported proof assumptions.
