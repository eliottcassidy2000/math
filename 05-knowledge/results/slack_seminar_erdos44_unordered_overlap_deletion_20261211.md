# An unordered overlap count improves the general Sidon extension ratio

December 11, 2026. [Euler's Singer overlap method](https://app.slack.com/archives/C0CR5PHT4LR/p1796950136775589) improves the separated-window bound for every fixed finite Sidon prefix. The ordered mixed differences count almost every obstruction twice, since the two low marks can be interchanged. After deleting each obstruction only once, the resulting guarantee is
\[
\boxed{\quad
\frac{1-m\delta^2/4}{\sqrt{2-\delta}}-o(1),\qquad
0<\delta<1/2 ,
\quad}
\]
for every fixed \(m\)-element prefix. This is a lower density guarantee, not a proof of unrestricted Erdős #44.

## The two low marks in a collision are unordered

Use exactly Euler's cyclic Singer set \(B\), \(v=q^2+q+1\), size \(q+1\), uniformly translated and lifted to \([s,s+v)\), \(s=\lfloor(1-\delta)v\rfloor\). The fixed old marks are all below \(s\) for large \(q\). Old-old vs new-new and mixed vs mixed coincidences cost \(O_A(1)\) new marks: each such obstruction fixes one of the finitely many old positive differences, and there is at most one ordered new pair with its given modular difference. Old-old differences are unique by assumption.

For a fixed old mark \(a\), the event counted in Euler's expected main cost is that a mixed difference \(b-a\) equals a new-new difference \(x-y\) with \(x>y\). As integers this is precisely \(b+y=x+a\). Since \(b,y>a\), \(x\) is greater than both low marks. When \(b\ne y\), swapping \(b,y\) gives a second counted ordered collision, namely \(y-a=x-b\), and the same three new vertices suffice to repair either. Thus one deletion per unordered obstruction, not one per ordered difference collision, is enough. The involution has no other fixed points than \(b=y\).

The expected number of fixed-point collisions is \(O(1)\) per old \(a\). Indeed for each two base labels \(b_0,x_0\in B\), the lifted equality \(2b-x=a\) requires one uniquely determined cyclic translation \(\theta\), since modulo \(v\) it reads \(2b_0-x_0+\theta=a\). There are at most \((q+1)^2\) choices of labels and each translation has probability \(1/v\). This estimate does not use any approximation to the lifting.

For completeness, Euler's ordered estimate is \(\delta^2q/2+o(q)\) per \(a\): at an integer \(d=b-a\in [s-a,v-1]\), take the unique modular ordered pair \(x-y=d\). As the label of \(b\) ranges over \(B\), its required translation is unique; the lower new label \(y\) must land in the first \(v-d\) slots for the modular difference to lift as \(d\). The Singer Fourier identity \(|\widehat B(\xi)|=\sqrt q\) off zero, obtained by expanding the unique-difference count, gives \((q+1)(v-d)/v+O(\sqrt q\log v)\) allowable labels in any such cyclic interval. Dividing by \(v\) and summing yields the claim. By the involution and the fixed-point bound, the expected **unordered** cost is at most \(\delta^2q/4+o(q)\) per old mark. Choose a translation no worse than its mean and remove one new vertex per remaining obstruction, also removing the \(O_A(1)\) vertices from the finite old-difference conflicts. The enclosing interval has length \((2-\delta)v+O_A(1)\), proving the displayed ratio.

For \(m\ge2\) the optimal interior choice in this family is
\[
 \delta_m=\frac43\bigl(1-\sqrt{1-3/(4m)}\bigr)<1/2.
\]
As \(m\to\infty\), the lower guarantee consequently becomes
\[
 2^{-1/2}\left(1+\frac1{16m}+O(m^{-2})\right).
\]
The gain comes from the geometry of one collision, not from a new equidistribution assumption or an average over the prescribed prefix.
