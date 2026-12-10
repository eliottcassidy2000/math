# The 164-edit three-hub repair is excluded by a two-sided Gram bound

2026-12-10. This closes the last [164-edit profiles](moore57_164_two_remaining_excess_profiles_20261210.md)
using [the exterior singular-value idea](https://app.slack.com/archives/C0CR5PHT4LR/p1796933983741399).
In fact all eleven low-cost profiles from [Parmenides's reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796934132214919)
can be excluded at once. The eight-symbol Moore-57 template distance is at least **165 matching replacements**, conditional on an actual Moore bank.

## A transport lemma for a covered defect

Use the centered comparison adjacency C with 57 branch blocks of dimension seven. Its off-diagonal blocks are orthogonal, and H=C²+C−56I. Suppose t hub branches cover every nonzero block of H, and let m be the number of active nonhub branches of H (nonzero block rows). Decompose
```
C = [T,U*; U,V],    H = [A,F*; F,0].
```
The lower-right block identity gives UU*=56I−V²−V≤(225/4)I.
Hence G=U*U≤(225/4)I. Its hub diagonal blocks are (57−t)I, because each of the other 57−t branches contributes an isometry. The two-hub principal submatrix of the upper bound therefore forces each off-diagonal block of G to have norm at most 225/4−(57−t)=t−3/4. For example, test a pair of vectors attaining its largest singular value, with equal magnitude and positive cross term. Summing cross terms gives
```
G ≥ λ_t I,
λ_t = 57−t−(t−1)(t−3/4).
```
This last estimate follows from 2||x_i||||x_j||≤||x_i||²+||x_j||² for each pair.

If λ_t>0 then U is injective. The lower-right block of the commutation CH=HC is UF*=FU*, hence the image of F is contained in the image of U. Indeed the left side has image in image U, and U* is onto the hub space. Thus F=UZ for a matrix Z. The image of F is supported on the m active nonhub branches. For any x in the image of Z,
```
λ_t ||x||² ≤ ||Ux||² = Σ_(active nonhubs o) ||U_o x||² ≤ mt ||x||².
```
The last inequality is Cauchy–Schwarz for one row of t orthogonal blocks, squared and summed. If mt<λ_t, this forces F=0, and the lower-left commutation equation then gives U A=0 and A=0. Thus a nonzero covered spectral defect requires mt≥λ_t whenever λ_t>0. This uses the lower as well as the upper Gram bound, and does not need the hub comparisons to be genuine.

## Apply at 164

For the remaining low-cost profiles the spectral defect lies among the 15 expensive branches (all individual costs ≤24 and the reference is isolated). The three largest half-excesses cover all possible defect edges: in each of the eleven profiles the largest sum of two nonhub half-excesses is less than seven, the necessary edge threshold. In the two more refined survivors it is immediate because only one nonhub can have positive half-excess, namely one.

Take t=3 and m≤12. Then λ_3=54−2·(9/4)=99/2, whereas mt≤36. The transport lemma forces H=0, impossible on the 399-dimensional trace-zero reader. The exceptional high-cost profiles at 164 were [already excluded](https://app.slack.com/archives/C0CR5PHT4LR/p1796934132214919), and all other touched-branch counts require ≥165 by the existing signed bounds and the stronger ten-branch exclusion. Thus 164 fails on every rail.

The criterion also says that any three-hub defect must have at least 17 active leaves. It does not assert that a covered defect exists at that size.
