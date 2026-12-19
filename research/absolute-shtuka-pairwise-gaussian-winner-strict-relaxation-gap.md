# The π/2 winner relaxation is strictly too large

The [integrated Cantelli upper bound](./absolute-shtuka-pairwise-gaussian-winner-integrated-cantelli-upper.md) is sharp if only the separate threshold-variance constraints are kept. The actual limsup square-root winner constant is **strictly smaller than π/2**. This proof does not compute the improved constant. The extra ingredient is monotonicity of the *same rival counts* at two thresholds.

Write m for the number of rivals, M=√m, and condition on the marked uniform score U=1−x/M. Set q(x)=Pr(win | U), f=q/(1−q), and set both to zero for x>M. For y<M let T_y be the number of rivals above 1−y/M divided by M. Its conditional mean is y, its unconditional variance is y(1−y/M)/M, and T_y≥T_a whenever y≥a. For x≥y, a win forces T_y=0, so Var(T_y | x)≥ y² f(x). Here and below the index x means conditioning on the marked score.

Now let a≤x<y. A win forces T_a=0, but need not force T_y=0. Nevertheless on average T_y on the nonwinning event contributes at least a to its conditional mean, since T_y≥T_a and all of T_a's mean is on that event. If p=1−q, the contribution above the unconditional-baseline allocation py is therefore at least (a−py)_+. A two-group variance calculation gives
```
Var(T_y | x) ≥ (a−(1−q(x))y)_+² / [q(x)(1−q(x))].
```
In particular this is at least 4(a−(1−q(x))y)_+², which is continuous in q and safely defined at the endpoints. Add the two disjoint regions and integrate using the uniform marked score. For fixed 0<a<y<M:
```
y² ∫_y^∞ f(x)dx + 4∫_a^y (a−(1−q(x))y)_+² dx ≤ y(1−y/M).
```
The first term alone is the old bound.

Suppose there were a sequence of laws with ∫q→π/2. The old tangent proof compares to f_*(x)=1/x² and q_*=1/(1+x²), with w(x)=x⁴/(1+x²)². The difference π/2−∫q decomposes exactly into two nonnegative numbers:
```
∫ [q_*+w(f−f_*)−q] dx
 + ∫ w′(y) [1/y−∫_y^∞ f(x)dx] dy.
```
Both must tend to zero. On every compact interval away from zero, the first integral forces q→q_* in measure: its pointwise integrand is exactly (q−q_*)²/(1−q), by simplifying the tangent error to z/(1+z), and hence is at least (q−q_*)². The second integral, since w′>0, forces the tail deficit to zero in L¹ on every such interval.

Take a=1 and all y in [11/10,6/5]. For q=q_*, the positive part in the extra term is bounded strictly away from zero on x∈[1,21/20], because there 1−q_*≤(21/20)²/[1+(21/20)²]<3/5 and y≤6/5. The same integral is bounded below uniformly for the candidate sequence, by convergence in measure of q on that x interval. The two-threshold constraint therefore bounds the tail deficit 1/y−∫_y^∞f below by a fixed positive number throughout the y interval. This contradicts its L¹ convergence to zero. Thus even asymptotic near-attainment of π/2 is impossible for genuine joint score laws; cross-threshold monotonicity cannot be discarded.

The construction of a best law and the exact constant remain open. This concerns comparison statistics under fixed Gaussian pair laws, not arithmetic gluing.

## An explicit gap of 1/4000

The same estimate is quantitative. Take I=[1,11/10] and J=[11/10,6/5], so all x in I satisfy 1≤x≤y for y in J (ignore endpoints). On I the comparison profile q_*≥100/221, hence 1−(1−q_*)y≥1−(121/221)(6/5)>1/3. Put D₁=∫(q−q_*)² over I, which is bounded above by the first contribution to the deficit. On the subset where |q−q_*|≤1/12, the positive part stays above 1/3−(6/5)(1/12)>1/5. Its measure is at least 1/10−144D₁. For y in J, w′(y)/y²=4y/(1+y²)^3≥4(11/10)/(1+(6/5)^2)^3>3/10. Hence the second contribution to the deficit is at least
```
(3/10)(1/10)·4(1/5)^2 · max(0, 1/10−144D₁)
 = (3/625) max(0, 1/10−144D₁).
```
Adding D₁, the expression is at least 3/6250, because (3/625)·144<1. In particular the uniform explicit bound π/2−1/4000 holds for √m times the marked winner probability whenever √m>6/5. The constants are chosen for a short rational check rather than optimality.
