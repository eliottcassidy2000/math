# All high-moment Cantor excursion scales above the return cost

Extend [Shannon's two-excursion calculation](https://github.com/eliottcassidy2000/math/blob/8785b4060a35d90d6173eca54fdbbc4eeedfd693/research/shannon-erdos367-cantor-high-moment-two-excursion-asymptotic.md). Use F and C from that proof, and set R(x)=F(1−x)/F(x), R_j=R(3^(−j−1)), B=R(2/9). Then for even s→∞ the entire ladder of relative exponential scales *above C* is given by
```
(3ρ_s−1)/(2C^s) = 1 + (R_0 B)^s + Σ_(0≤j<s) R_j^s + O(s C^s).
```
Their decreasing order begins R₀≈.796606, R₁≈.569556, R₀B≈.540567, R₂≈.500238, then R₃,R₄,… decreasing to C≈.466275. Thus at any fixed depth in this ordering there is an ordinary finite asymptotic expansion, with coefficient one on every displayed scale. This concerns the marked Cantor grid law.

## Expansion

In Shannon's notation G_s(x)=H_s(x)/F(x)^s. For |x|≤4/9 it is even and uniformly bounded, and λ_s=3ρ_s=1+O(C^s). Take L=s in the greedy iteration there. For 0≤x≤1/3 rewrite it exactly in terms of G_s on the children. With x_j=x/3^j, the negative side has effective weight R(x_j)^s and argument (1−x_j)/3, while the positive side has weight (F(1+x_j)/F(x_j))^s and argument (1+x_j)/3. This uses F(3y)=cos(πy)F(y). All these arguments lie in [0,4/9]. The main term is 1+O(sC^s) by λ_s=1+O(C^s) and the near-zero cosine bounds. Factors λ_s^(−j−1) may be replaced by one with aggregate error O(s²C^s R₀^s)=O(sC^s), since all side ratios are at most R₀<1. In particular uniformly on [0,1/3],
```
G_s(x) = 1 + O(s R₀^s).
```
Here R is strictly increasing, since F is positive and strictly decreasing on [0,4/3]; the positive-side ratio never exceeds the negative-side ratio.

First take x=2/9. The immediate negative term is B^s times 1+O(sR₀^s). Every later negative term has base at most R(2/27)<.55. Every positive term has base at most C/F(2/9)<.49: F(1+x_j)≤C, and F(x_j)≥F(2/9). Also B R₀<.55. Thus G_s(2/9)=1+B^s+O(s·.58^s).

Next take x=1/3. Its immediate negative term contributes R₀^s+(R₀B)^s+O(s·(.58R₀)^s). All later negative terms have child argument ≤1/3 and give Σ_(1≤j<s)R_j^s with aggregate error O(s²(R₁R₀)^s). The immediate positive ratio is <.17; later positive ratios can be bounded by C/F(1/9)≈.470, but to reach the stronger remainder one uses that F(1+y)/F(y) is decreasing on [0,1/3]: the logarithmic derivative of F is strictly decreasing wherever the cosines are positive. Thus the ratio is ≤C for every y≥0. The whole positive sum is O(sC^s) using the uniform boundedness of G_s. The numerical inequalities .58R₀<C and R₁R₀<C finish the remainder bound. Finally, the zero-state eigenvalue relation in Shannon's note identifies G_s(1/3) with (3ρ_s−1)/(2C^s).

All comparisons are separated and can be verified by truncating the product and bounding the omitted tail via the cosine Taylor inequality; for example .7965<R₀<.7967, .5694<R₁<.5697, .6784<B<.6788, .5001<R₂<.5004 and .4661<C<.4665 suffice for the relevant scale comparisons. For a fixed number of retained scales, the omitted later R_j terms are at most s times the next excluded base to the power s and are little-o of the last retained scale. No claim is made about the return-scale coefficient O(sC^s) or the unrestricted Erdős product.
