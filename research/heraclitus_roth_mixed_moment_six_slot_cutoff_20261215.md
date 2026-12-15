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

Constructive replay: all coarse targets modulo 32 were passed through the explicit residue selection and repair for n=6 through 10, yielding mixed counts 5120, 6144, 7168, 8192 and 8192. Independent residue-state generation confirmed the five-slot hole modulo 32 (although the exact target is present modulo 16). Neither enumeration is needed for the proof.

**Transfer boundary.** This is a sharp stability threshold for a local three-moment observer. It explains when a fixed low-precision reading is enough and when an extra digit detects a singular packet. It does not provide a common integral height bound, change a Roth cap, or construct an absolute shtuka.