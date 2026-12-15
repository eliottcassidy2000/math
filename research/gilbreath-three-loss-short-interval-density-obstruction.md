# A short-interval density obstruction for the synchronized three-loss plateau

The [15015 wheel](https://github.com/eliottcassidy2000/math/blob/9eb198f29e12fe1c97a5a00209019d199e4a92eb/research/gilbreath-three-loss-15015-wheel-prime-13-refinement.md) still permits the synchronized half-cost walk. That walk cannot evade a separate **density** obstruction when it is required to give *consecutive* primes. The result is asymmetric in the endpoints: it bounds the **lower** prime of the plateau, not just the span or upper endpoint.

Suppose \(p_0=A>3,\ldots,p_L\) are consecutive primes with
\[
p_{j+1}-p_j=2(1+Ht_j),\qquad t_j\in\mathbf Z_{\ge0}.
\]
This is the specific terminal progression required in the odd three-loss branch. Because two twin gaps cannot follow each other above 3, each two successive gaps have total at least \(2(H+2)\). For every subinterval \(J\) of the plateau, of length \(Y\), this forces
\[
\#\{p\in J\}\le 2+\frac{Y}{H+2}.
\]
The estimate is for *every* physical subinterval and is independent of the wheel class and of the order of repairs. The whole plateau has span at least \(2(H+2)\lfloor L/2\rfloor\).

[Baker–Harman–Pintz, p. 562 of the original article](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31), give a lower bound of \(0.09 A^{21/40}/\log A\) for the number of primes in the forward interval of length \(A^{21/40}\), once \(A\) is sufficiently large. In particular:

*If \(A\) is in that sufficiently-large range and \(H+2\ge25\log A\), the actual consecutive-prime plateau has span strictly less than \(A^{21/40}\).* Otherwise its first short interval fits inside the plateau; the displayed upper bound there is \(2+0.04 A^{21/40}/\log A\), below the unconditional lower bound for large \(A\).

In terms of the two plateau parameters, this yields for sufficiently large \(A\) the unconditional disjunction
\[
A>\min\left\{\exp((H+2)/25),
\ \big(2(H+2)\lfloor L/2\rfloor\big)^{40/21}\right\}.
\]
It does not require the synchronized alternation or any other periodic pattern. When \(H\gtrsim L\) and \(H\gg\log A\), the lower endpoint moves on the \(L^{80/21}\) scale, rather than a quadratic span scale. Equivalently an actual plateau above the analytic threshold must have either \(H=O(\log A)\) or \(LH\ll A^{21/40}\). This may be applied inside the plateau at any starting prime that leaves room for the relevant short interval.

**Numerical scope.** Substituting the current certificates \(L\ge345744867380\) and \(H\ge345744867421\) puts the *second term* on the order of \(10^{44}\). This is **not a certified numerical exclusion up to \(10^{44}\)**: it applies only once \(A\) is above the threshold of the analytic theorem. The explicit wheel certificates remain the unconditional numerical statements in their stated ranges. A productive next step is either an explicit lower count of primes in the specific forward intervals as short as the required half-cost span, or a depth-growing bound on \(L\) and \(H\) that eventually contradicts this analytic density fence.

This argument does not apply to a sequence obtained by selecting or deleting intermediate primes. Its essential new inequality upper-bounds *all* primes in a physical subinterval using the fact that the plateau uses consecutive labels.
