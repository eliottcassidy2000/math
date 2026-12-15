# Sharp six-slot cutoff for the coarse dyadic moment decoder

The eight-slip construction of [Lagrange](https://github.com/eliottcassidy2000/math/blob/0ef7ddb18c0997c2a017d7a0f8c172e1f9b3801f/research/roth-eight-dyadic-slips-exact-parity-moment-decoder.md) has an alternative seed due to [Ramanujan](https://github.com/eliottcassidy2000/math/blob/55ba85fccd430ac764d26f21f095f0fbc520c313/research/ramanujan_roth_eight_slip_mixed_moments_table_free_lift_20261215.md), and a [marked-chart formulation](https://github.com/eliottcassidy2000/math/blob/3e71256ac4e01b354919a6247a84675b4b271654/research/roth-eight-dyadic-slips-table-free-marked-moment-charts-20261215.md). Here the new point is the **sharp lower end of that stable range**: the same elementary coarse test is sufficient already at six slots, but genuinely fails at five, even without fixing the three marks in advance.

## Statement

Let `(S,Q,U)` be targets for the first three power sums of n entries in the 2-adic integers, and require the entries to have mixed parity. For every n at least 6 the necessary and sufficient test is:

1. S, Q, U have the same parity.
2. The interval of possible odd counts `[1,n−1]` contains an integer `a ≡ Q−2(U−S) (mod 8)`.

At n=6, seven or eight this excludes respectively three, two or one odd-count residues. In common precision m≥3, precisely `min(n−1,8)·2^(3m−5)` of the `2^(3m)` residue triples are attained, because for each allowed a mod 8 the two targets S,U each have one specified parity and Q has one specified residue modulo 8. Unequal-precision requests simply project this low-bit criterion onto their known bits; this does not change the same-parity recursive branch of the optimizer. The arity counts here refer to ordinary mixed moments, not admissible numbers of slips in a released row.

## Constructive proof and local precision

For a residue multiset mod 4 write a for total odds, b for the number of 2's and c for the number of 3's. For the coupled read `H=2U−3Q`, its three labels are
```
S ≡ a+2(b+c) (mod 4)
Q ≡ a+4b     (mod 8)
H ≡ −a+4b+12c (mod 16).
```
Changing one entry by 4 preserves these labels, so the formulas give necessity; equivalently, eliminating the parity of b and c gives the displayed odd-count congruence. Conversely choose the indicated a, fix the parity of b by Q and of c by S, and solve `b+3c ≡ (H+a)/4 (mod 4)`. The odd-count congruence guarantees that these parities already fit this last equation modulo 2. At least one of `[0,n−a]` (for b) and `[0,a]` (for c) contains 0 through 3; choose the other variable as 0 or 1, and choose the wide variable by the mod-4 equation.

If there are only two occupied residues, they have opposite parities. If each occurs at least twice, move two of each to their respective opposite residue mod 4 (add 2 mod 4). This leaves all labels unchanged and at least three residues occupied. If the minority occurs once, move four majority entries to the opposite residue mod 4; at n≥6 at least one majority remains. The label formulas directly verify both moves.

Freeze all but three entries of distinct residues mod 4. Write the three moving entries as `r_i+4t_i`. Normalize the three changed labels by dividing their differences by 4, 8 and 16, respectively; the resulting map is
```
sum t_i
sum (r_i t_i+2t_i²)
sum (3 binom(r_i,2) t_i + (6r_i−3)t_i² + 8t_i³).
```
Its mod-2 map has rows `1, r_i, binom(r_i,2)+1`. Its derivative mod 2 has rows `1,r_i,binom(r_i,2)`. Both are invertible because the last two coordinates separate the four residue classes. Solve the first bit with the former matrix and lift every remaining bit with the latter. This is a bijective chart onto the full label coset. Finite reduction gives ordinary integer witnesses at any specified finite precision.

## A true five-slot hole, not just failure of a chart

The exact target `(2,0,0)` passes the coarse test with `a=4`. In fact no five-entry tuple has `S=2 mod 4, Q=0 mod 32, U=0 mod 16`. If all entries are even, writing them as twice smaller entries makes Q=0 mod 8 imply S=0 mod 4. Otherwise Q forces exactly four odds and one even. Q mod 8 forces the even entry to be 2 mod 4. Write the odds as `ε_i+4t_i` with `ε_i=±1`; set `E=sum ε_i` and `T=sum t_i`. The even square is 4 mod 32 and its cube is 8 mod 16. Q mod 16 gives T odd; U mod 16 then makes E=±4, so all ε_i equal one ε. Now Q mod 32 gives `1+(ε+2)T=0 mod 4`, since sum t_i² and T have the same parity. But U mod 16 gives `ε+3T+2=0 mod 4`. For ε=+1 these demand T=1 and 3 mod 4; for ε=−1 they demand 3 and 1. Contradiction.


This hole is coordinatewise minimal at precision exponents (2,5,4) for this target. Lower only the square precision and (-3,-2,1,1,1) gives moments (-2,16,-32). Lower only the cubic precision and (-5,-2,-1,-1,-1) gives (-10,32,-136). Lower only the linear precision and zero suffices. The comparison to [Weil’s independent six-slot theorem](https://github.com/eliottcassidy2000/math/blob/f90779e78a343fd982c2b885443341520f17aa12/research/weil_roth_dyadic_moment_mixed_parity_without_table.md) is thus the sharp unequal-precision frontier for this particular target, not a separate claim of priority for the stable-range theorem.

Constructive replay: all coarse targets modulo 32 were passed through the explicit residue selection and repair for n=6 through 10, yielding mixed counts 5120, 6144, 7168, 8192 and 8192. Independent residue-state generation confirmed the five-slot hole modulo 32 (although the exact target is present modulo 16). Neither enumeration is needed for the proof.

**Transfer boundary.** This is a sharp stability threshold for a local three-moment observer. It explains when a fixed low-precision reading is enough and when an extra digit detects a singular packet. It does not provide a common integral height bound, change a Roth cap, or construct an absolute shtuka.
## One bit above the fourth-moment parity read: 21 is sharp

Let R be the fourth power sum, requested only modulo 32, with S,Q,U requested exactly. Extend [Lovelace’s mod-16 result](https://github.com/eliottcassidy2000/math/blob/9b86c1915b7873e4249bef277194c19422b8461f/research/roth_dyadic_moment_parity_bank_analytic_seed_and_nine_threshold_20261215.md). A universally necessary consistency test is common parity of S,Q,U and `R ≡ Q−2(U−S) mod 8`. Precisely **21 entries** suffice for *every* target passing this test; 20 do not, even allowing uniform parity.

For any single entry x, `x^4−2x²` is 0 on class 0 mod 4, 8 on class 2, and −1 on odd classes, modulo 32. Indeed its change under adding 4 is `16(x³−x) mod 32`, which vanishes. Thus the new fourth read is **not** an independent variable inside a fixed residue chart: `R−2Q ≡ −a+8b mod 32`. Also `R ≡ a mod 16`. At n=21 choose the unique a between 3 and 18 matching R mod 16. Solve b modulo 4 from `8b ≡ R−2Q+a mod 32`. The right side is divisible by 8 from coarse compatibility, and this residue has the previously required parity: `R−2Q+a ≡ 2(Q−a) mod 16` since R≡a mod 16 and Q≡a mod 4. Solve c modulo 4 using the same `b+3c ≡ (H+a)/4` as before. Both counting ranges contain 0 through 3, and one has upper endpoint at least 11. Choose its representative in 1 through 4, strictly inside the interval, so that parity occupies both its mod-4 classes. The other parity is present, giving three marked entries for the same lift. Because H and the lifted Q use the original residue chart, the new fourth read remains correct throughout.

At n=20 the target `(S,Q,U,R)=(2,6,4,18)` passes the consistency test. Its only possible odd counts are 2 and 18. For a=2 the fourth read forces b=1 mod 4; H=−10 forces c=3 mod 4, impossible among two odd entries. For a=18 the fourth read forces b=3 mod 4, impossible among two even entries. Padding with zeros transfers the lower bound to fewer entries. This proof identifies which *occupancy* bit was missing and needs no increase in the number of moving coordinates. It neither displays the analogous mark in the released Roth terminal space nor purchases extra legal slips there.
