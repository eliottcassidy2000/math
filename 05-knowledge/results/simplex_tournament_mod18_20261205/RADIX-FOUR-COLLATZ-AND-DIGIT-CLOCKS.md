# One radix-four digit, two Collatz decisions, and three different digit clocks

Sources: [the four-law valuation tree](FOUR-LAWS-FRACTAL-TOURNAMENT.md), [mod-12/48 branch clocks](../collatz48_branch_nemenyi_probe_20261130/README.md), [triangular–Fibonacci character labels](../f64_56_63_64_paley_and_fibonacci_fano_20261204/README.md), [the arithmetic Fano quadrangles](../three_arithmetic_fano_quadrangles_20261204/README.md), [the digit-cubing quotient](../decimal_cube_divisor_alphabet_collatz_independence_20261204/README.md), and [the line-plus-point defect](../fano_quadrangle_defect_collatz_holonomy_20261204/README.md). The first-four-prime set also has an explicit March precedent linked from the Fano note; the triangular–Fibonacci set appears in the June 16 computation. These are inherited sets, not newly classified here.

## 1. The low radix-four digit really gives two branch decisions

Let T_ε(x) be the halved Collatz shortcut, with ε=+1 or −1 on odd inputs and x/2 on even inputs. Write x=4k+d, d=0,1,2,3. The two-step rules are exact (keywords 0=even,1=odd, earliest first):
```
d | plus word | T_+²(x) | minus word | T_-²(x)
0      00          k          00           k
1      10          3k+1       11           9k+1
2      01          3k+2       01           3k+1
3      11          9k+8       10           3k+2
```
The plus word just reads the two bits of d low first. The minus word first swaps digits 1 and 3, by the negation conjugacy. At later blocks read the current digit, not the next unchanged digit of x. The affine multiplier and carry explain the difference. For example x=3 contains only the first nonzero digit but after a plus block the new x is 8, whose low digit is 0 and next digit is 2. A more direct mismatch at the very next block is x=1: T_+²(1)=1 and the first block repeats, rather than turning into zero as the raw digit shift would.

A residue mod 12 can be specified exactly as (d,k mod3). The outgoing residue mod3 is:
```
plus:  (k mod3, 1, 2, 2)  in digit order 0,1,2,3
minus: (k mod3, 1, 1, 2).
```
The 00 block transports the lane; a block with an odd step resets it, with the last odd sign and any trailing halving deciding the result. This is a rule for the mod-3 output, not a deterministic mod-12 self-map. For the latter at two steps supply mod 48: four dyadic bits specify the current two parity bits plus the next two, and the mod-3 tag comes separately.

In the uniform finite-cylinder limit, the two-step Markov chart is exact: start uniformly on integers and pass to the limit for finitely many blocks. The two-bit parity blocks are independent uniform by the [Bernstein–Lagarias parity conjugacy](https://websites.umich.edu/~lagarias/doc/bernstein.pdf); the initial mod-3 tag is independent by CRT. For a fixed sign the next low digit is therefore uniform independent of the past and the outgoing lane, which is the deterministic value above. In the plus case lane 0 survives only through repeated digit 0; the nonzero stationary masses at 1,2 are 1/3,2/3. For the minus case swap them. For example the plus rule sends all nonzero mass to lane 2 with probability at least 1/2 at each block and lane 1 with probability at least 1/4, yielding the displayed stationary pair directly by solving the 2×2 rule. This limit is not a claim that a single positive orbit samples the stationary distribution.

## 2. The literal p-valuation measure gives another law, not the uniform one

This paragraph applies the shortcut to the exponent V as an **integer address**, not to the original integer whose p-valuation is V. Let r=1/p and Pr(V=v)=(1−r)r^v. Write V=4K+D. Independence of D,K is exact by the geometric law. Define
```
w_d = (1−r) r^d/(1−r^4),      z_j = (1−r^4) r^(4j)/(1−r^12).
```
These are Pr(D=d) and Pr(K≡j mod3). The law of the outgoing lane 0,1,2 is exactly
```
plus:  (w0 z0, w0 z1+w1,    w0 z2+w2+w3)
minus: (w0 z0, w0 z1+w1+w2, w0 z2+w3).
```
Switching the sign moves precisely the nonuniform digit-2 weight between lanes 1 and 2 at this readout. Digit 1 or 3 can change its parity word without changing this lane. This weighted reset is therefore a concrete way to distinguish information that the binary track remembers from information the mod-3 quotient keeps. Unlike the uniform model, the four branches do not have probability 1/4, and the new current-address distribution is not in general the shifted geometric input.

The older decimal cube-basin comparison fits at one precise seam: the digit-cube sum C(x) satisfies C(x)≡x mod3, because each cube equals its base mod3 and 10≡1 mod3. Thus its **mod-3** output follows the same reset at T_ε²(x). A decimal basin or an individual digit cube modulo 10/11 is not determined by that reset.

## 3. The four Fibonacci numbers label the four digits without an arbitrary permutation

For m odd let d=(m−1)/2 mod4. The [triangular–Fibonacci numbers](https://fq.math.ca/Scanned/27-2/ming.pdf#page=1) m=1,3,21,55 give d=0,1,2,3, in that order. The quadratic-character exponents ((m−1)/2 mod2,(m²−1)/8 mod2) are (low, low XOR high) of d: the explicit Gray change of coordinates used in the old Fano charts. For the signed Collatz address m=2x−ε, this digit is x−1 mod4 on the plus sheet and x mod4 on the minus sheet. These are **address** readings, not the parities of the Fibonacci numbers themselves.

Using the inherited three memberships P (first four primes), U (decimal units), Q (nonidentity fifth roots modulo 11), the existing chart becomes:
```
d | m   | character bits | P | U | Q
0   1         00           2   1   4
1   3         11           3   3   3
2  21         01           5   9   9
3  55         10           7   7   5
```
- U: multiplying by 3 modulo 10 is d↦d+1 mod4. It is an actual radix-four odometer on this label chart. Cubing is inversion, d↦−d: it is exactly the swap 1↔3 that relates the plus and minus two-step parity **decoders**. This does not intertwine their integer carry maps.
- Q: cubing runs 4→9→3→5→4, the address cycle (0 2 1 3), and squaring inverts this cycle. It is not the decimal multiply-by-3 clock in this same marked chart.
- P: the labels stand for prime coordinates (including 2,5 which are not decimal units), with no intrinsic modular cycling operation specified by membership.
- R={9,4,2,5}: these are the old line {2,4,5} plus the point 9, so their XOR is the label 9, not zero. Hence no injective affine map from the two digit bits into the fixed Fano chart has image R. A one-letter repair changes one point on the line, as in the prior defect note. A mere permutation of the digit addresses cannot repair it.

**Joint symmetry obstruction.** The decimal inversion (1 3), realized also by the two-sign Collatz decoder, exchanges neighbors on the mod-11 cube cycle (0 2 1 3). Conjugating that transposition by the cycle supplies all adjacent swaps around it. Thus the two specified clock operations generate the full S4 on addresses. In particular no single orientation of the six tournament arcs, and no single distinguished opposite-edge matching, is invariant under both clocks. Choosing a seed for the radix-four tournament necessarily retains a frame. There is a valid weaker exchange: both motions are symmetries of the *unoriented* four-point affine space, because AGL(2,2)=S4. This explains why the Fano incidence can persist while the oriented tournament cannot be intrinsic to all the clocks at once.
