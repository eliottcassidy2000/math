# Two composition-factor sums recover the split ternary input height

Fix the minimal-field p=3,e=1 rotation. At the first complete rung subtract the fixed companion J's composition-factor multiset (equivalently remove that distinguished factor). For j≥3 let m_j be the multiplicity of GL_j(2) among the remaining nonabelian simple composition factors. These simple groups are distinguished by order. Put
```
N = Σ_j m_j,
S = Σ_j (−1)^j m_j.
```
Then S is always 0 or ±2 and the input height is recovered by the uniform formula
```
T = N − |S|/2.
```
In particular it does not require identifying the top rank, an orbit's ancestry, or knowing the completion time.

In the [all-height six-phase computation](gauss-split-ternary-all-heights-six-phase-exact-completion.md), the live rectangular launches have adjacent axes (b+1,b) and there are floor(T/2) such launches. They finish as full rectangles, either separate or paired by the whole-factor wreath swap; swapping copies changes only cyclic composition factors. Each launch thus contributes two to N and zero to S. At odd T there is exactly one additional equal-rank terminal tensor: at T=1,3,5 it has two rank-three factors (with the nonsplit natural cocycle extension, no flip); at larger odd T it is the flipped square. Its contribution is two to N and ±2 to S, with sign set by the square rank. There is no such final tensor at even T. This proves the formula, including T=1 where there are no rectangle launches.

This simplifies the earlier top-two-ranks decoder: one linear mass and one alternating mass suffice. The raw completion time is not injective (for example T=9 and 10 both finish at 14); the terminal group and even these two sums of its composition factors do not forget the input. The terminal's binary character count measures a different, reusable output; it need not be used to recover T.