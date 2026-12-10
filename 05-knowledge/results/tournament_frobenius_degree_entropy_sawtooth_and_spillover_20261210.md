# Tournament entropy changes odd Frobenius degree at a sharp spillover threshold

December 10, 2026. The [first entropy bound](https://github.com/eliottcassidy2000/math/commit/fd9e43593050977c09aae91b031ec66ca7376a39) gave \(r^2/(2\log_q r)\) for \(r\) tournament-marked points over a fixed binary field \(q\). The next term is not smooth: a single odd degree dominates, and just after its capacity fills it can beat the next odd degree by parking its overflow at **three times** the original degree.

Let \(T_r\) denote the same descended-class count (either of the two center spaces in that note), and let \(L=\log_q r\). The strong count has the same log asymptotics by the previously proved strong proportion. Denote the available geometric capacity of degree \(e\) in a twisted center by \(C_e=e\,I(e)\).

**Interior of a degree plateau.** Fix \(\epsilon>0\). If \(D\) is odd and \((1+\epsilon)q^{D-2}\le r\le(1-\epsilon)q^D\), then
\[
 \log_2 T_r=\frac{r^2}{2D}+O_{q,\epsilon}(r).
\]
In particular the coefficient at scale \(r^2/L^2\) relative to the smooth main term is \(-(D-L)/2+o(1)\). At this level the degree has an actual geometric meaning: in the nonnegative twisted count, all but \(O_{q,\epsilon}(L)\) geometric vertices of a typical support have degrees dividing \(D\). The proper divisors of \(D\) together can contain only \(O_q(r^{1/3})\) vertices.

**Capacity boundary.** For odd \(d\to\infty\) and \(r=q^d(1+t/d+o(1/d))\) with fixed real \(t\),
\[
 \boxed{\displaystyle
 \log_2 T_r=\frac{r^2}{2d}
  -\min\!\left(\frac23\max(t,0),1\right)\frac{r^2}{d^2}
  +o_q(r^2/d^2).}
\]
Below \(t=3/2\) the degree-\(d\) option wins, even for a positive overflow of order \(r/d\); above that threshold the degree-\((d+2)\) option wins. At equality this calculation does not break the tie.

## Upper bound: the pair law localizes one degree

Use the earlier setting: each twisted fixed center has a projected line with at most ten geometric points deleted. Before deletions \(C_e\le q^e+1\), and the sum of capacities through \(x\) is \(O_q(q^x)\). For large odd \(e\), \(C_e=q^e+O_q(q^{e/3})\): all proper subfield degrees divide \(e\), hence are at most \(e/3\), and their total geometric size is bounded by a geometric series. There are \(2^{O_q(r)}\) possible unordered supports, uniformly in the finite set of twisted centers. Consequently the log count differs from the maximum attainable orbit exponent by \(O_q(r)\) (the finite averaging weights are harmless).

For a fixed support with \(b\) Frobenius cycles choose two geometric vertices independently uniformly and let \(U,V\) be their degrees. The earlier gcd orbit formula gives the exact exponent
\[
 E=\frac{r^2}{2}\,\mathbb E[1/\operatorname{lcm}(U,V)]-\frac b2.
\]
This includes the diagonal where the two sampled vertices land on the same Frobenius cycle. The capacity bound gives \(\Pr(U\le L-x)\ll_q q^{-x}\). Thus for \(M=\max(U,V)\),
\[
 \mathbb E[(1/M-1/L)_+]=O_q(L^{-2}).
\]
Indeed for \(M\ge L/2\) bound the integrand by \(2(L-M)_+/L^2\) and integrate the geometric tail; the remaining event has probability \(O_q(1/r)\).

If \(U,V\ge L/2\) are distinct odd degrees, their lcm is at least \(3\min(U,V)\), so \(1/\operatorname{lcm}(U,V)\le 2/(3L)\). Combined with the positive-excess bound, this shows that any profile with \(E\ge r^2/(2L)-O_q(r^2/L^2)\) has \(\Pr(U\ne V)=O_q(1/L)\). It has a dominant degree \(a\) of mass \(1-y\), \(y=O_q(1/L)\), because \(\max_e\Pr(U=e)\ge\sum_e\Pr(U=e)^2\). Such high exponents are always attainable by a nearly pure odd degree \(L+O_q(1)\).

Now let \(z=\Pr(U\nmid a)\). The dominant degree contributes \(1/a\) on same-degree pairs and on pairs with a divisor of \(a\); its pairs with a nondivisor have weight at most \(1/(3a)\). Both vertices outside the dominant degree contribute \(O_q(L^{-3}+1/r)\): if at least one degree is at least \(L/2\), use weight at most \(2/L\), and otherwise use the small-degree capacity bound twice. This first gives \(\mathbb E[1/\operatorname{lcm}(U,V)]\le 1/a+O_q(L^{-3}+1/r)\), forcing \(a=L+O_q(1)\) for a high-entropy profile, with the lower bound on \(a\) also following from \(C_a\le q^a+1\). Every proper divisor of \(a\) is now \(<L/2\), so the outside pairs with at least one large degree have total mass at most \(2zy\). We obtain the sharper, one-sided inequality
\[
 E\ \le\ \frac{r^2}{2a}
  -\bigl(\tfrac23-O_q(1/L)\bigr) \frac{zr^2}{a}
  +O_q(r).
\]
This is the cost for placing vertices at degrees that do not divide the dominant degree.

## Attainment and switching

On an interior plateau, capacity precludes a dominant \(a<D\), and \(a>D\) loses order \(r^2/L^2\) against \(D\). To get the lower bound, take as many degree-\(D\) points as possible, correcting the residue modulo \(D\) by at most one point of large odd degree congruent to \(r\bmod D\), at most \(3D\). The degree-\(D\) exponent alone is \(r^2/(2D)-O_q(r)\). The sharpened upper bound proves the result. For the typical-support statement, choose the constant in \(zr=O(L)\) large enough that the resulting linear exponent penalty beats both the \(2^{O_q(r)}\) support count and the linear loss in the lower bound. Proper divisors have total capacity \(O_q(q^{D/3})\).

At the boundary near \(q^d\), no \(a<d\) can dominate. If \(a\ge d+2\) the best upper bound is \(r^2/(2(d+2))+O_q(r)\); the same almost-pure construction at \(d+2\) attains this to \(O_q(r)\). If \(a=d\), the capacities of \(d\) and all its proper divisors imply \(z\ge \max(t,0)/d+o(1/d)\) in the lower-bound sense. The sharpened bound gives the factor \(2/3\).

For a matching degree-\(d\) construction, put as many vertices as capacity permits in degree \(d\), leaving all but \(O(d)\) of the excess in degree \(3d\). Explicitly, first choose an optional odd residue-correcting degree \(e\le3d\), congruent to \(r\bmod d\), with \(e\ge d\) when used. Then choose the largest allowable number \(m\) of degree-\(d\) points with \(m\equiv(r-e)/d\bmod3\) (put \(e=0\) if no correction is used); the rest uses degree \(3d\). The degree-\(3d\) capacity is ample. This realizes dominant mass \(1-\max(t,0)/d+o(1/d)\) and the cross weight \(1/(3d)\) exactly. The minority-minority pairs and the optional degree cost only \(o(r^2/d^2)\). Taking the better of the two constructions proves the formula.

Compared with the unweighted-support clock, here the \(\gcd\) multiplicity in tournament choices forces almost every geometric point onto one common degree. The emerging ternary step is precise: \(3d\) is an odd foreign degree attaining the largest possible cross weight with a block of degree \(d\) without being its own degree or a divisor. No absolute shtuka definition or cross-characteristic transfer is assumed.
