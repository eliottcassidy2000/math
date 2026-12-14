# All moment orders for the Poisson(2) omission certificate

This extends [Cayley's sharp five-moment certificate](https://github.com/eliottcassidy2000/math/commit/481bb0f5b2986ff5e57c7c425afa8227bdd7fbb0) for the first-visit approach to [Erdős #422](https://www.erdosproblems.com/422). It solves the discrete moment problem used by that approach, not the moment convergence or the late-first-hit problem for Hofstadter Q.

Let C be a nonnegative integer random variable and suppose E binom(C,j)=2^j/j! through order d. For every odd d≥3, the least possible hole mass is
\[
B_d = \sum_{j=0}^{d-2}\frac{(-2)^j}{j!}+
      \frac{2^{d-1}}{(d+1)(d-2)!}.
\]
It is attained. The same number is the infimum when the next, even moment is also specified, but then it is **not attained**. For orders 0,1,2 the infimum is zero, attained, and B₃=B₄=0. In particular the sharp odd bounds at 5,7,9 are 1/9, 2/15, 71/525. Their gap from the Poisson hole mass satisfies \(e^{-2}-B_d\sim 2^d/(d+1)!\) as odd d→∞.

## Dual polynomial

Take the Lagrange basis polynomial at node zero on the nodes
\[
V_d=\{0,1,\ldots,d-2,d,d+1\}.
\]
Equivalently multiply the normalized factors \((1-c/j)\) over the positive nodes. It equals 1 at zero and is nonpositive at every other nonnegative integer: the factor \(1-c\) is nonpositive, and the remaining roots are adjacent pairs (2,3), (4,5), …, (d,d+1), whose products cannot be negative on integer c. Its degree is d, so its expectation is determined by the given moments. To identify that expectation and prove sharpness, exhibit a matching law on these nodes.

## Matching law and positivity

Let \(w_{d+1}=2^d/(d+1)!\), \(w_d=0\), and, for i between zero and d−2, put \(m=d-2-i\) and
\[
w_i=\frac{2^i}{i!}\left[
 \sum_{k=0}^{m}\frac{(-2)^k}{k!}
 -(-1)^m\frac{2^{m+1}}{(m+3)m!}\right].
\]
The two highest binomial moments give exactly \(w_{d+1}\) and \(w_d\). To obtain the others, subtract the contribution of node d+1 and perform triangular binomial inversion on nodes 0 through d−2. The alternating binomial sum in that inversion is
\(\sum_{k=0}^m(-1)^k\binom{m+3}{k}=(-1)^m\binom{m+2}{m}\).
This gives the displayed formula and matches every moment including mass one.

For odd m, the brackets are zero at m=1, positive at m=3, and positive thereafter because the odd alternating Taylor sums starting at m=5 are positive and increasing; the correction adds. For even m=0,2,4 the brackets are 1/3, 1/5, 1/7. For even m≥6 the even Taylor sum is above \(e^{-2}\), while the subtracted magnitude decreases from \(128/(9\cdot720)<e^{-2}\). Thus this is a probability law. Its mass \(w_0=B_d\) equals the dual expectation because it is supported on contact nodes. The alternating tail after d−2, minus the final correction, has leading term \(2^d/(d+1)!\): divide by \(2^{d-1}/(d-1)!\), expand the first three tail terms and subtract \((d-1)/(d+1)\).

## The invisible even moment

This matching law has \((d+1)\)-st binomial moment \(w_{d+1}\), exactly half the new required moment. Any law attaining the odd bound must be supported on \(V_d\) by the dual inequality, and the degree-d moments determine its weights uniquely there. Hence it cannot satisfy the extra even moment at the same exact hole mass.

For approximation, first mix the matching law with an arbitrarily small fixed fraction \(\epsilon>0\) of the actual Poisson(2) law. This puts a positive cushion at every node and leaves a positive deficit in the extra moment. Let \(G(x)=\prod_{v\in V_d}(x-v)\), a monic polynomial of degree d+1. Add mass equal to the missing expectation of G divided by G(R) at a large integer R; simultaneously subtract that mass times the Lagrange interpolation weights at R from the original nodes. This preserves all moments through d and increases the expectation of G by exactly the deficit, hence fixes the \((d+1)\)-st moment. Node adjustments are \(O(1/R)\), so the positive cushion suffices. Let R→∞ and then \(\epsilon\to0\). This yields the same infimum with a finite high-occupancy spike approximating it; the extra even moment alone buys no robust improvement. The law at d=3 (on 1 and 4) also witnesses the first three smaller orders.

## Conditional use for Hofstadter Q

For a target band, evaluate the degree-d minorant with the *measured* binomial moments, and subtract the proportion of previously unseen labels whose first visits occur after the stop. If the first seven moments tend to Poisson(2) and late first hits are negligible, this guarantees \(2/15\) rather than \(1/9\) permanent holes in the asymptotic band. Neither assumption is proved. The point of the exact moment calculation is to identify which statistics would actually improve a certified statement: a new odd moment can help, while the next even moment cannot do so without a tail or support bound.

## When a true occupancy cap makes the even moment useful

If \(C\le K\) for an integer \(K\ge d+3\), the sharp bound for the first \(d+1\) moments is instead
\[
\Pr(C=0)\ \ge\ B_d+\frac{(d-1)2^d}{K(d+1)!}.
\]
Multiply the odd minorant \(P_d(c)\) by \(1-c/K\); it remains a minorant on the capped integers. Its moment expectation is the displayed value: \(cP_d(c)\) vanishes on the odd extremal support, its leading coefficient is \(-1/[(d-2)!d(d+1)]\), and the extra prescribed raw moment exceeds that of the odd extremizer by \(2^d\).

For sharpness let \(G=\prod_{v\in V_d}(x-v)\). Add mass \(2^d/G(K)\) at \(K\) and change the old weights by \(-2^d/((K-v)G'(v))\). This is the Lagrange operation above, so the moments match and the law has only contact nodes. Here it is nonnegative already for \(K\ge d+3\): if \(G'(v)<0\) the weight increases; this includes the zero-weight nodes \(d-3,d\). For \(v=d+1\) the positivity threshold is \(K-v\ge2\). For the other positive \(G'\) nodes \(v=i\), \(m=d-2-i\) is even. The required threshold is
\[
K-i\ge
\frac{2^{m+2}}{m!(m+2)(m+3)\,[\sum_{k=0}^m(-2)^k/k!-2^{m+1}/((m+3)m!)]}.
\]
The right side is 2, 2, and \(4/9\) at \(m=0,2,4\), and less than 2 for \(m\ge6\) by the bracket bound \(>1/10\) and decreasing factorial ratio. Thus all weights are legal. This prices exactly how an even moment becomes informative when arbitrarily high escape spikes are forbidden.

## Measured seventh-moment upgrade

For the same legal prefix of length \(2^{23}\) and band \([2^{20},2^{21})\), the observed hole fraction is 13.52558136%, and the measured seventh-degree minorant certifies 13.31705706%. Ninth and eleventh certify 13.51649602% and 13.52550767%. The observed largest occupancy was 12: this is a fact about the finite horizon, not a uniform cap for Q. Repeat visits after the stop still cannot repair a hole except on their first arrival, and no control of future first hits is inferred.

## Readout in the measured binomial moments

For arbitrary measured \(\mu_j=\mathbb E\binom Cj\) the same degree-d polynomial reads
\[
\sum_{j=0}^{d-2}(-1)^j\mu_j+
\left(1-\frac{2}{d(d+1)}\right)\mu_{d-1}
-\frac{d-1}{d+1}\mu_d.
\]
Indeed the evaluation at nodes 1 through d−2 vanishes, at d−1 it is \(-2/[d(d+1)]\), and at d it vanishes again; forward differences give the coefficients. Thus if each measured binomial moment through order d has absolute error at most \(\eta\), the certificate loses at most \(d\eta\). The improvement does not require delicate cancellation among huge coefficients in the natural binomial basis; large tail uncertainty would enter by changing the high empirical moments themselves.
