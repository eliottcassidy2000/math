# Signed fourth moments: fifteen balanced sites, nineteen for a lone opposite sign

This combines [Shannon's four-marked dyadic chart](https://github.com/eliottcassidy2000/math/blob/1769413789feaac3c26a85180b1ba4873d053449/research/roth_fourth_moment_full_marked_chart_and_sharp_25_slots_20261215.md), [Gauss's full-first-three / fourth-mod-32 comparison](https://github.com/eliottcassidy2000/math/blob/9cff0ee1271c8e39337706d95c8941025b29e3d7/research/roth_dyadic_fourth_moment_mod32_sharp_twenty_one_slots_20261215.md), and the [sharp seven-site signed three-moment theorem](https://github.com/eliottcassidy2000/math/blob/ba0a1656fd6e27c184e04299d8f0524b197a4b25/research/signed-dyadic-three-moment-sharp-seven-width.md). It concerns an arithmetic comparison of two signed parts, not a license to change signs in the original Roth rows.

Fix the signs of the N entries. Denote the first four signed moments by \(Z,W,U,V\), and put \(I=2U-4Z+W,\ J=V-2W\). The finite label is \((Z\bmod4,W\bmod8,I\bmod16,J\bmod32)\). The universe consists of the 256 labels attained by arbitrary unsigned packets: by Shannon's theorem all are attained at uniform width 25, and it contains every signed label because the unsigned generators have finite order, so their negatives already belong to the unrestricted unsigned monoid. Let s be the minority sign count. Then the minimum total width for universal coverage is as follows, with s held fixed (and N≥2s):
\[
\begin{array}{c|c|c}
s & \text{first three exact, fourth mod 32} & \text{all four exact on a four-marked chart}\\\hline
0&21&25\\
1&19&19\\
2&17&17\\
3,4&15&17\\
s\ge5&\max(15,2s)&\max(15,2s)
\end{array}
\]
The intermediate column is sharp even without any requirement on marked slots. For s=3,4 the base-label comparison alone does not rule out an unrestricted full fourth-moment construction below 17; the enhanced-label addendum now proves the same sharp lower bound without marking. Overall, when the sign pattern can be chosen, the least width is **15 even for unrestricted exact realization**, because all patterns of width 14 miss labels while 5|10, 6|9 and 7|8 already give the full marked chart at 15.

## Why signed local lifting still works

Shannon's normalized four rows \((\Delta Z/4,\Delta W/8,\Delta I/16,\Delta J/32)\) have integral coefficients and an invertible normalized Jacobian for one variable in each mod-4 residue. In the signed map the only change is multiplication of the corresponding Jacobian column by \(\epsilon_i\), a unit. Modulo 2 the value equation is unchanged, so the same seed-bit and Hensel construction applies. For the intermediate column, one marks any three distinct residues as in the three-moment chart; the correction to J is still a multiple of 32 on each such residue sheet, and fixing W exactly means fixing \(V\bmod32\) is equivalent to fixing J. This proves the full precision statement wherever the respective seed exists.

## Finite occupancy certificate and exact boundaries

A signed coordinate of residue r adds the label vector
\[
\epsilon\,(r,r^2,2r^3-4r+r^2,r^4-2r^2).
\]
Starting with label zero and mask zero, add each choice of r=0,1,2,3 and OR its residue bit into the mask. Retaining the mask separates bare feasibility, a seed with three distinct residues, and a seed with all four. The [finite certificate](../experiments/signed-dyadic-fourth-moment-width.js) computes the exact counts for both signs by this recurrence. The boundary rows, grouped by ascending minority size, are:
\[
\begin{array}{c|c|c}
N&s& (\text{any},\,\text{three-marked},\,\text{four-marked})\\ \hline
14&0,1,2,3,4,\ge5&(192,184,128),(216,216,192),(232,232,216),(240,240,224),(240,240,232),(240,240,240)\\
15&0,1,2,3,4,\ge5&(208,200,144),(232,232,208),(248,248,232),(256,256,240),(256,256,248),(256,256,256)\\
16&2,3,4&(255,255,247),(256,256,252),(256,256,255)\\
17&1,\ge2&(252,252,240),(256,256,256)\\
18&1&(255,255,252)\\
19&1&(256,256,256)
\end{array}
\]
Adding zero on either side preserves a witness and its mask. Thus the saturation and obstruction bounds propagate to exactly the widths claimed. For the unsigned intermediate threshold the certificate also records 255 labels at 20 and all 256 with three marks at 21; the uniform full chart is Shannon's 25 with one label missing its fourth mark at 24. The finite part is a single small label-state calculation, not a search through higher-precision 2-adic values.

The sign split is structural. Balancing enough entries changes which low-order labels coexist and sharply lowers the construction budget, without changing the analytic local lift. It also loses the positive-square interpretation of the unsigned charge: a signed moment cancellation cannot by itself bound the height of a nonzero global packet.

## Addendum: all full-precision widths are sharp even without marking

Gauss's concurrent [unsigned mod-64 obstruction](https://github.com/eliottcassidy2000/math/blob/5fc957aaa656ddfd179b01f94503a1e162c03c26/research/roth_four_exact_dyadic_moments_unrestricted_sharp_25_20261215.md) suggests testing the enhanced label \((Z\bmod8,W\bmod16,I\bmod32,J\bmod64)\). For the signed problem this settles the two unresolved minority sizes. Changing an input by 8 fixes this enhanced label; this follows directly from the expansions for the four normalized rows (each becomes even), so one may enumerate r modulo 8 **without a residue occupancy mask**. The unrestricted label universe has 4,096 elements: every one of the 256 base labels has all 16 one-bit extensions by Shannon's full marked chart.

The [enhanced-label finite certificate](../experiments/signed-dyadic-fourth-moment-precise-lower-bound.js) gives the following genuine obstructions:
- At 3 positive and 13 negative sites, only 4,080 of 4,096 labels occur. The compatible target \((Z,W,U,V)=(1,7,3,19)\) is absent.
- At 4 positive and 12 negative sites, exactly **one** label is missing. The target \((4,4,8,20)\) gives that label.
- With uniform signs at 24 sites, there is exactly one enhanced label missing, in agreement with Gauss's independent proof.

These target labels are in the unrestricted universe and thus are genuine compatible exact targets (any exact completion in the same base label lifts). At 17 sites the previously established four-marked construction supplies every label and every exact completion for minority sizes 3 and 4. Therefore the full-precision column above is not merely a bound for a marked chart: **every entry of it is the exact unrestricted width**. Lower widths with the same minority size pad by zeros on the majority side. This is still a local signed moment theorem, not evidence that the Roth terminal witness permits signed slips or ignores the height constraint at infinity.

**Short analytic proof of the two signed missing labels.** The finite check above gives their counts; their absence individually does not require the enumeration. Let h be the signed odd count and b,c the signed counts of residues 2,3. In the first target \(V=19\) pins \(h=3,-13\) at split 3|13, and in the second \(V=20\) pins \(h=4,-12\) at 4|12. In both cases the extremal h forces the even and odd entries onto opposite sign sides. For the residue seed,
\[
 (Z_*,W_*,I_*,J_*)=(h+2(b+c),\,h+4b+8c,\,-h+12b+52c,\,-h+8b+64c).
\]
Normalize a residual target by scales \(4,8,16,32\), writing its low bits as \(x,y,z,t\). A shift of an entry in residue \(0,1,2,3\) contributes, respectively, one of \(1001,1100,1010,1110\) (or zero) to those bits. Signs vanish in this one-bit difference. Thus absent residues 0,1,2,3 respectively force \(t=0\), \(x+z+t=0\), \(x+y+t=0\), and \(x+y+z+t=0\), all over \(\mathbb F_2\).

Here are the allowed families from the coarse I and J congruences, using one representative in each row. The listed bit vector of the target violates the indicated constraint every time:
\[
\begin{array}{c|rrr|c|c}
\text{target split}&h&b&c&\text{absent residue}&(x,y,z,t)\\\hline
3|13&3&-3&0&3&1011\\
3|13&-13&3&-2&0&1101\\
4|12&4&-2&0&3&1101\\
4|12&4&-2&4&1&1111\\
4|12&-12&0&-2&2&1000\\
4|12&-12&4&-2&0&1011
\end{array}
\]
Within the positive-h families only b can vary by multiples of four; it changes residual bits by \(0011\), preserving their forbidden parity. Within the negative-h families only c can vary by multiples of four and it changes bits by \(0010\), likewise preserving each forbidden check. Thus each target's obstruction is a comparison among whole residue families, not a claim that the unsigned missing label copied over unchanged.
