# Exact fixed-start coefficient at the critical Haar clock

S277, Dec 11, 2026. This upgrades the [critical order bound](https://github.com/eliottcassidy2000/math/commit/a17ccc41157930a85135dae11e144ed103b6959e) to a genuine limit for **every** positive fixed test start. [Cauchy's parallel proof](https://github.com/eliottcassidy2000/math/commit/818857b382db570b9510388cac808eea3804ace1) motivates keeping overshoot coupled to the positive path. There is no fixed integer ROOT claim.

At \(x=x_*\) use the iid survival tilt with pole \(z\), mean clock length \(\mu\), and centered log-multiplier increments \(Y=\ell\log2-\log6\). Put \(S_n=\sum_{i\le n}Y_i\), \(D_n=\frac13\sum_{i=1}^n e^{-S_i}\), and let \(V(u)\) be the strict descending ladder-height renewal function of this walk, counting the zero epoch (so \(V(0)=1\)). Define
\[
 c_+=\frac1{\sqrt\pi}\exp\left(\sum_{k\ge1}\frac{\Pr(S_k\ge0)-1/2}{k}\right).
\]
This series converges absolutely by Berry–Esseen. Write \(\Pr_H^\uparrow\) for the chain started at height \(H\), with the transition of the walk killed below zero and transformed by \(V\). Its height \(U_i\) defines \(D^\uparrow=\frac{e^H}{3}\sum_{i\ge1}e^{-U_i}\).

For every \(y>0\) and any \(H\ge\max(0,\log(3y))\),
\[
 \lim_{t\to\infty}\sqrt t\,\Pr_{x_*}(D_{\tau_t}<y\mid T\ge t)
 = c_+\sqrt\mu\, V(H)\Pr_H^\uparrow(D^\uparrow<y)>0.
\]
The right-hand side is independent of the protective floor \(H\). The unconditioned joint probability has this same coefficient multiplied by \(z^{-t}/[3\mu(1-z^{-1})]\). In particular there is no clock phase in the leading critical coefficient.

## Deterministic letter time

Let \(q_n(H)=\Pr(\min_{i\le n} S_i\ge-H)\) under the tilt. [Sparre Andersen's factorization](https://journals.msp.org/mscand/article/view/2916), the absolutely convergent correction series above, and monotonicity in \(n\) give \(q_n(0)\sim c_+/\sqrt n\) by the monotone Tauberian theorem. As in the preceding proof, \(q_n(H)\ll(1+H)/\sqrt{1+n}\). For point endpoints \(u,v\ge0\), the killed kernel obeys \(Q_n(u,v)\ll(1+u)(1+v)/(1+n)^{3/2}\), by splitting into thirds and using the ordinary lattice bound for the middle. Thus the depth-at-most-\(H\) ladder-epoch coefficient at time \(k\) is \(O_H((1+k)^{-3/2})\): reverse the letters preceding the new strict minimum and apply the killed bound to the reversed, sign-changed walk with endpoint in \([0,H]\). There are boundedly many point endpoints in the interval since the endpoints at each time form a translated lattice of fixed span. Decomposing at the minimum gives a convolution of those ladder coefficients with \(q_{n-k}(0)\). For \(k\ge n/2\) its contribution is \(O_H(n^{-1})\); for the earlier indices dominated convergence gives \(q_n(H)\sim c_+V(H)/\sqrt n\).

The Markov property and \(q_n(u)\ll(1+u)/\sqrt{1+n}\) show that conditional finite prefixes given survival to \(n\) converge to the \(V\)-transformed chain; they also prove the harmonic identity for \(V\) by dominated convergence. To control the affine sum after letter \(K\), apply the killed point bound at its intermediate height and the survival upper bound for the remaining time. For fixed \(H\), after dividing by \(q_n(H)\),
\[
 E\!\left[\sum_{j=K}^n e^{-S_j}\,\Big|\,\min_{i\le n}S_i\ge-H\right]
 \ll_H K^{-1/2}
\]
uniformly for \(n\ge K\). The sum of \(e^{-u}(1+u)^2\) over each translated lattice is uniformly finite; splitting at \(n/2\) bounds the time convolution by \(O((K^{-1/2}+n^{-1/2})n^{-1/2})\) before division. In the transformed law the summands likewise have expectations \(O_H((1+j)^{-3/2})\), since \(V(u)\ll1+u\). Hence \(D^\uparrow\) is finite a.s. and the affine sum under the finite survival law converges to it.

### No atoms: two words with one landing and two debts

Under the transformed law \(U_n\to+\infty\) a.s.: the killed point bound weighted by \(V(U_n)/V(H)\) gives \(O_{H,M}(n^{-3/2})\) for \(U_n\le M\). From a sufficiently large height \(u\), the two length words \((2,3)\) and \((3,2)\) are both admissible. They have the same final height, but the first term of the affine debt differs, while the second term is equal. Their probabilities are equal, each \(p_2 p_3 V(u+Y_2+Y_3)/V(u)\), where \(p_i\) here denotes tilted mass. Those probabilities are bounded below at large \(u\). Indeed a renewal function has \(0\le V(u)-V(u-a)\le V(a)\) up to endpoint conventions, by exposing the first ladder height above \(u-a\); and \(V(u)\to\infty\).

Given either of those words, the future law and its scale are the same; achieving any fixed debt requires two different residual debts. The sum of those two residual atom probabilities is at most one. Thus for all large \(u\) the largest atom of the future debt distribution starting there is bounded away from one, uniformly. Along the event that \(D^\uparrow\) equals any prescribed constant, its conditional probabilities given the first \(n\) letters would tend to one by martingale convergence, contrary to this bound as \(U_n\to\infty\). This proves atomlessness and licenses every \(y\), not just continuity points.

Since \(D_n<y\) implies the floor event for this choice of \(H\), the deterministic-time probability is asymptotic to \(c_+V(H)\Pr_H^\uparrow(D^\uparrow<y)/\sqrt n\), in the sense of the scaled limit even before checking positivity. Positivity follows from the previously proved lower bound, or from constructing a fixed large initial lift in the transformed law.

## Conversion to literal crossing time

Tilted clock lengths have an exponential moment, so for any fixed \(\delta>0\) the first crossing lies between \((1-\delta)t/\mu\) and \((1+\delta)t/\mu\) except with exponentially small probability. The affine event decreases with letter time. Sandwich between deterministic endpoints and send \(\delta\to0\) to obtain the literal crossing coefficient under the tilt. This also proves that the earlier event at literal level \(t-\lfloor t^{1/4}\rfloor\) differs from the target event in probability \(o(t^{-1/2})\), since both are decreasing events with the same leading constant.

The original Haar likelihood reweights by \(z^{-O_t}\), with \(O_t\) the overshoot. Given the earlier crossing word, the residual level is at least \(\lfloor t^{1/4}\rfloor/2\) except with probability exponentially small in \(t^{1/4}\), by the uniform geometric overshoot tail. On that earlier history the conditional expected last weighting is \(g_*+O(e^{-c t^{1/4}})\), where \(g_*=1/[3\mu(1-z^{-1})]\) by the rational renewal generating function of the clock. Replacing the affine event by the earlier one costs \(o(t^{-1/2})\) even under the weight, since it is bounded by one. Thus the weight multiplies the leading coefficient by \(g_*\) and conditioning cancels it. The critical two-sided order already proved makes the limiting coefficient strictly positive.
