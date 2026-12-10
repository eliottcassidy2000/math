# A linear rectangle charge and a simultaneous outside cut

Combine [Shannon's occupied-rectangle accounting](https://github.com/eliottcassidy2000/math/commit/827c44114be026acbdd31f0c37503716dc784edc), [Cauchy's linear charge](https://github.com/eliottcassidy2000/math/commit/55999cf8), and the [randomized outside coloring](https://github.com/eliottcassidy2000/math/commit/6eb03e68). Let a triangle-free graph have a balanced pentagon core of class size \(m\), with edges only between consecutive classes, \(D\) missing core edges in those five slabs, and \(b\) outside vertices. Assume no outside vertex has more than \(m/2\) neighbors in two **nonconsecutive** core classes. There is no per-core-vertex bound on missing degree. For an outside vertex \(x\) write \(a_i(x)=|N(x)\cap V_i|/m\) and \(Q(x)=\sum_i a_i(x)a_{i+1}(x)\). Then one can bipartize by deleting at most
\[
 m^2-\frac D5+\frac{mb}{5}+\frac{12m}{5}\sum_x Q(x)
            +\frac{b^2}{5}
 \ \le\ m^2+\frac{mb}{5}+\frac{b^2}{5}
            +\left(\frac{12b}{5m}-\frac15\right)D.
\]
In particular \(D\le m^2/100,\ b\le11m/10\) imply the sharp \((5m+b)^2/25\) bound. Also \(D\le3m^2/50\) suffices at \(b=m/2\), and \(D\le2m^2/45\) at \(b=2m/3\). This is a partial-core theorem, not the whole of Erdős #23.

## A randomized linear charge at a weak vertex

Pick a uniform core break. An outside vertex is colored opposite a selected anchor class. Normalize its five neighbor counts by \(m\). For a weak vertex, all counts are at most \(1/2\); let \(A\) be its largest count and \(B\) the larger of its two nonconsecutive counts. Select these two classes with equal probability. In cyclical order, taking the two selected positions to be 0 and 2, write the counts as \(A,U,B,C,V\), with \(C\le B\), \(U,V\le A\). The expected core deletion divided by \(m\) is
\[
 F=\frac{A+B}{5}+\frac{4U+3C+3V}{5},
 \qquad Q\ge A(U+V)+BC.
\]
Indeed positions at distances one and two from the selected class disagree with it in four and two of the five breaks, respectively. Write \(\kappa=12/5\). Then
\[
 F-\kappa Q \le f(A)+g(B),\quad
 f(A)=\frac A5+A(4/5-\kappa A)_++A(3/5-\kappa A)_+,\quad
 g(B)=\frac B5+B(3/5-\kappa B)_+ .
\]
If \(A\ge4/(5\kappa)\), \(f(A)=A/5\le1/10\) and \(g(B)\le\max(1/10,\,4/(25\kappa))=1/10\). If \(A<4/(5\kappa)\), the two positive-part branches give \(f(A)\le8/(25\kappa)\) by maximizing the relevant quadratics. Since \(B\le A\) we also have \(g(B)\le4/(25\kappa)\): below its kink use its quadratic maximum, and above its kink use \(B/5\le4/(25\kappa)\). Their sum is at most \(12/(25\kappa)=1/5\). Thus \(F\le1/5+\kappa Q\) in both cases.

## Strong vertices and outside edges

For a strong vertex select a maximizing class deterministically. Write its weight \(A>1/2\), \(u\) for the sum of the two adjacent weights, and \(c,d\) for the two nonconsecutive weights. The assumption gives \(c,d\le1/2\), and the expected charge is \(F=(4u+2c+2d)/5\). If \(c+d\le1/2\), the excess over \(1/5\) is at most \(4u/5\le(8/5)Au\). Otherwise \(c+d-1/2\le\min(c,d)\le4cd\), so the excess is at most \((8/5)(Au+cd)\). Both bounds are \(\le\kappa Q\). This works even if another adjacent weight also exceeds \(1/2\).

Two adjacent strong vertices cannot select the same class: their strictly more-than-half neighborhoods there would intersect. For an edge with a weak endpoint, independent fair anchor choices give coincidence probability at most \(1/2\). Distinct selected classes have the same core color in at most three of the five breaks. Thus any outside edge is uncut with probability at most \(4/5\), and their total cost is at most \(b^2/5\) in expectation by Mantel. The core itself pays exactly \(m^2-D/5\). Triangle-freeness forces the rectangle at each occupied adjacent pair of an outside neighborhood to be missing, so \(m^2Q(x)\le D\), proving the two bounds.

For \(D\le m^2/100\), comparison with the target gives the inequality
\[
 (4/25)b^2-(m/5)b+(12b/(5m)-1/5)D\le0.
\]
It is convex in \(b\), and at \(b=11m/10\) its largest value over the allowed \(D\) is \(-m^2/500<0\); at \(b=0\) it is nonpositive. Direct substitution gives the other two stated thresholds.
