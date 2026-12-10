# The extra level-11 rails lift after exactly quadratic ramification

[Euler's averaging obstruction](https://app.slack.com/archives/C0CR5PHT4LR/p1796879642344239) prevents any lift modulo \(p^2\) over the unramified base, even when the labels can leave the proportional rail. The [rank-two skew block at the three singular branches](https://github.com/eliottcassidy2000/math/commit/cdd9cdd4d4478cb10f3a1e13d88ae9e6b753355a) gives a matching positive construction: each residue chart lifts over every complete DVR extension of ramification degree \(e\ge2\), and over no unramified extension. In particular adjoining a square root of \(p\) is sufficient without changing the residue labels.

Work over the unramified complete base \(O_0\) carrying the given residue coordinates (over \(\mathbb F_{23}\) or \(\mathbb F_{43^2}\) in the listed branches). Normalize the stress via one unit coordinate. Remove the constant kernel vector, and eliminate the unit skew block of rank \(2n-4\) by congruence. The remaining \(3\times3\) skew block has integral entries \(P,Q,R\), with \(dQ,dR\) linearly independent in the residue circulation base and \(dP=0\), as computed in the singularity proof. Thus \(Q,R\) can be used as actual coordinates on the formal stress neighbourhood, by the integral implicit function theorem. Retain the unused stress coordinates \(y\), centered at their chosen lifts.

In the residual label kernel the distinguished first coordinate is a unit. Separate its scale and the arbitrary constant shift, and set it to 1 for the two remaining equations. If the transverse label coordinates are \(u,v\), the equations, up to signs that can be absorbed in the coordinates, are \(Q=Ru,\ P+Rv=0\). After eliminating \(Q\) the latter is of the form
\[
P(R,Ru,y)+Rv=0.
\]
The expression \(P(R,Ru,y)-P(0,0,y)\) is divisible by \(R\) in the formal integral power series ring. Move its quotient into \(v\), defining \(v'\). This is an invertible change of charts; it fixes the residue point because \(dP=0\) there. The exact local equation is now
\[
R v'+g(y)=0,\qquad g(y)=P(0,0,y).
\]
The unused label coordinates \(u\), the scale, and the translation remain free in this form.

At \(R=v'=y=0\), \(g(0)\) vanishes in the residue field. Its \(p\)-valuation is exactly one: if it were divisible by \(p^2\), these zero coordinates would already give a lift of the residue section modulo \(p^2\), contrary to the averaging obstruction. Its first derivatives also vanish modulo \(p\). Thus over any unramified extension, every lifted \(y\) at the residue point keeps \(g(y)\equiv g(0)\bmod p^2\), while \(Rv'\) is divisible by \(p^2\). No lift exists.

Now let \(O'\) have uniformizer \(\varpi\) with \(v_\varpi(p)=e\ge2\). Keep \(y=0\) and all unused coordinates at their chosen base values. Choose
\[
R=\varpi,\qquad v'=-g(0)/\varpi .
\]
Both lie in the maximal ideal, and they solve the equation exactly. The implicit coordinate changes converge in the complete DVR, so this produces actual marked labels and a normalized unit stress, not just a lift at one finite depth. For \(e=2\) both corrections have valuation exactly one.

More generally on this fixed slice the valuation allocations are \(v_\varpi(R)=a,\ v_\varpi(v')=e-a\), \(1\le a\le e-1\). At precision \(H>e\) with residue size \(Q_0\), each allocation has exactly \((Q_0-1)Q_0^{H-1}\) ordered solutions: choose \(R\) of order \(a\), then solve for \(v'\) modulo \(\varpi^{H-a}\) and choose its \(a\) remaining digits arbitrarily. Thus the exact count on the slice is
\[
(e-1)(Q_0-1)Q_0^{H-1}.
\]
This is a local semistable slice \(Rv'=-p\cdot\mathrm{unit}\), not a claim that the whole gluing space is semistable. The arithmetic obstruction disappears precisely when the two marked changes can share the valuation of \(p\); it cannot disappear by simply moving off the original proportional chart at the same unramified precision.
