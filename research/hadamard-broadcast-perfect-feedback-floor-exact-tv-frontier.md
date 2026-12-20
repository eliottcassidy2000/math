# The exact marginal-floor and TV frontier for perfect two-read feedback

This sharpens the [reflected positive-floor construction](https://github.com/eliottcassidy2000/abstract-structures/blob/c0111c51da072c3b5eab292ecca5a2c1fa9d5a68/concepts/exact-vs-noisy-traces/perfect-feedback-with-positive-marginal-floor.md). Require every single root-to-report probability in \([\epsilon,1-\epsilon]\), and standard joint pair TV at most \(\delta\) from the matched independent star. Among policies with **perfect adaptive accuracy**:

* No such policy exists when \(\delta<\epsilon\).
* If \(0\le\epsilon\le1/4\) and \(\delta\ge\epsilon\), the maximum gap is
\[
\frac12\min\{1/2,\;\epsilon+\sqrt{\delta-\epsilon+\epsilon^2}\}.
\]
* If \(1/4\le\epsilon\le1/2\) and \(\delta\ge\epsilon\), the maximum gap is \(1/2-\epsilon\).

This theorem does not rule out a nonperfect policy with larger gap at the same parameters. A floor on all joint atoms would be a different condition.

## Bound by keeping the two minority likelihoods named

Orient a perfect policy's starter so \(x=P(A=1\mid R=0)\), \(y=P(A=0\mid R=1)\) and \(x+y\le1\). Use B after A=0 and C after A=1, orienting each selected result to identify the root. For B put \(u=P(B=1\mid R=0)\) and \(v=P(B=0\mid R=1)\). Perfect discrimination wipes out both mismatched cells on A=0. In the matched star their conditional masses are \((1-x)u\) and \(yv\); the two checkerboard amplitudes sum in standard joint TV, so
\[
\delta\ \ge\ (1-x)u+yv.
\]
The AB fixed test has error at most \(x/2\), at most \((u+v)/2\), and at most \((1+x-y-u-v)/2\): bound the overlap on A=1 by its two root-0 masses, then by opposite-root masses in the two cells, then by the other two opposite-root masses. Similarly AC has the bounds with \(x,y\) exchanged and its own two marginal error probabilities. All four marginal error probabilities are at least \(\epsilon\).

Write \(r=2G\) where \(G\) is the perfect policy's gap, i.e. the best fixed bank's error. Then \(x,y\ge r\), \(u+v\ge r\), and the same sum bound holds for C. Consequently
\[
\delta\ge r\max(x,y)+(1-x-y)\epsilon.
\]
Indeed in the AB bound use \(1-x\ge y\), write it as \(y(u+v)+(1-x-y)u\), and apply the reflected bound for AC. Also \(\delta\ge\epsilon\) by using both individual floors in both original TV inequalities and taking their larger value. Taking the smaller of the two last fixed-error bounds gives \(G\le1/2-\epsilon\). And \(r\le1/2\) since \(x+y\le1\).

When \(r\ge2\epsilon\), put \(m=\max(x,y)\). For \(m\le1/2\), substitute \(x+y\le2m\): the right side is at least \(\epsilon+(r-2\epsilon)m\ge r^2+(1-2r)\epsilon\). For \(m\ge1/2\) it is at least \(r/2\), which is no smaller because \((1-2r)(r/2-\epsilon)\ge0\). In the low-floor regime the maximizing construction always has \(r\ge2\epsilon\), and inverting the bound gives the first formula.

## Attainment

For \(\epsilon\le1/4\), the linked reflected construction attains \(G=r/2\) at \(\delta=r^2+(1-2r)\epsilon\) for every \(2\epsilon\le r\le1/2\).

For the high floor, take \(A\) fair under each root. Under R=0 assign the four rows \((A,B,C)=(0,0,0),(0,0,1),(1,0,0),(1,1,0)\) the masses \(1/2-\epsilon,\epsilon,1/2-\epsilon,\epsilon\); under R=1 reflect all signs and interchange B and C. Then B on A=0 and C on A=1 give perfect decoding. Each continuation's marginal probabilities are \(\epsilon,1-\epsilon\). AB and AC each have error \(1/2-\epsilon\), and BC has error \(\epsilon\), no smaller in this regime. Joint pair TVs for AB and AC are \(\epsilon\), and for BC it is \(2\epsilon^2\le\epsilon\). As with the low-floor construction, all unused reports can be omitted, so a three-report law attains the full optimum among perfect policies.
