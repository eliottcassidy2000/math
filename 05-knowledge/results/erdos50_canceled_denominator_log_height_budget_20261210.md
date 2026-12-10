# Erdős #50: a height budget for the denominator primes that disappear

The [joint cancellation DAG estimate](https://github.com/eliottcassidy2000/math/commit/98c3f065af0a4b29f6171fc419f59578497b7804) counts arrows, and the [weighted witness forest](https://github.com/eliottcassidy2000/math/commit/1d3dac8939d2e915190bc721742726bcf73f6e82) counts powers of their labels. To bound the actual denominator height lost, charge each arrow by its **label to the witnessed power**, not just by its depth.

Keep \(Y=h^{-1}\), the independent log-totient head \(Z_Y\), and landing \(\mathcal A=\{Z_Y\in t+hI\}\) for a bounded interval \(I\) of positive length. Assume a finite positive derivative at \(t\), so centered growth is \(O_t(R)\) and \(\Pr(\mathcal A)\asymp h\), by the previous head comparison. For each selected prime \(p>P\), let \(d(p)\) be the largest \(v_p(q-1)\) over selected larger primes \(q\le Y\), or zero if none. Set
\[
 W_P=\sum_{p>P}d(p),\qquad C_P=\prod_{p>P}p^{d(p)},
\]
where both expressions use selected labels only. The actual squarefree quotient of removed denominator labels divides \(C_P\), restricted to primes above \(P\).

**Power cutoff.** For any fixed \(\alpha>0\) and \(\epsilon>0\), conditional on landing,
\[
 \Pr\big(\log C_{Y^\alpha}>(\max(0,1-2\alpha)+\epsilon)\log Y\,\big|\,\mathcal A\big)=o(1).
\]
In particular the estimate budgets the joint loss, not a sum of separate worst cutoffs for the \(j\)-th lost prime.

**Polylogarithmic cutoff.** For every \(\epsilon>0\), some constant \(K=K(\epsilon)\) satisfies
\[
 \Pr\big(C_{(\log Y)^K}>Y^{1+\epsilon}\,\big|\,\mathcal A\big)=o(1).
\]
Thus all cancellation above a polylogarithmic cutoff can erase at most about one power of the observation denominator, even with high arrows and arbitrarily many potential collisions.

## Paying back the parent weights

For each source with \(d(p)>0\), keep one arrow of that depth. This is an increasing witness forest. The total depth is \(W_P\); the height of the witness is exactly \(C_P\). If we instead need a witness of prescribed smaller depth \(D\), truncate depths and discard surplus arrows. Each nonsource vertex \(q_v\) has
\[
 q_v-1=k_v\prod_{u\to v}q_u^{d_u}.
\]
Delete all distinct selected vertices as in the earlier proof. On a shell \(M<p\le2M\) for the smallest leaf, freeze the other leaf labels and the \(k_v\). The monotone displacement again gives \(O_I(1+hM^2)\) integer candidates at any residual position, in a residual window of mass \(O_{t,I}(D/M)\); here \(O(D)\) vertices all lie above \(M\). The centered head bound costs only a fixed constant by restoring the tail. The same head law is used after dropping the absent-bit conditions.

Without reweighting, the odds product has one powered inverse factor per arrow and a multiplier reciprocal per nonsource, as in the prior forest bound. For an upper bound on weighted landing mass, multiply it now by the witness height \(\prod_{u\to v}q_u^{d_u}\). This cancels exactly those powered inverses. The remaining factors are just \(1/k_v\) and the leaf odds. The smallest leaf costs \(O(M^{-1})\) per candidate; the frozen leaves sum at most \(O(1+\log\log Y)\) each because their labels must be prime. The multiplier sum costs \(O(1+\log Y)\) each. Candidate counting may still ignore primality for the one moving leaf. The weighted spatial factor after multiplying by the residual mass is \(O_{t,I}(D(M^{-2}+h))\); summing shells gives \(O_{t,I}(D(P^{-2}+h(1+\log Y)))\).

## Uniform budget when the witness can grow

Write \(L=\log Y\). Use [the plane-forest encoding](https://github.com/eliottcassidy2000/math/commit/416ff5676c00a69750d21bd6917682b1f22f7a18): at most \(C^D\) plane-forest shapes and depth compositions; the designation of a smallest leaf costs at most \(2D\) and can be absorbed in this bound. A shape does not need to encode the total order of the labels: recursion from the leaves and the multipliers supplies all labels regardless of their order between incomparable vertices. For the unweighted argument the remaining inverse powers are bounded by \(M^{-D-1}\) after summing the frozen leaf labels with an integer inverse-power bound; all these constants grow at most exponentially in \(D\). Thus when \(D/P=o(1)\),
\[
 \Pr(\mathcal A,W_P\ge D)
 \ll_{t,I} D(CL)^D(P^{-D-2}+hP^{-D}).
\]
For weighted witnesses of total depth at most \(D\), sum over the shapes as above and apply the height threshold \(Y^b\) by dividing by \(Y^b\). This bounds
\[
 \Pr(\mathcal A,C_P>Y^b,\ W_P\le D)
 \ll_{t,I}
 D(CL(1+\log L))^D Y^{-b}(P^{-2}+h(1+L)).
\]
Constants and the bound may be enlarged for small \(Y\). The prime reciprocal bound matters here: an integer reciprocal bound on all frozen leaves would lose another full power of \(L\) per leaf.

For \(P=Y^\alpha\), choose fixed \(D>1/\alpha\) in the first inequality and then use fixed \(D\) in the second. After division by \(h\), the latter is \(o(1)\) for \(b>\max(0,1-2\alpha)\). For \(P=L^K\), take \(D=\lceil cL/\log L\rceil\) with \(c>1/(K-1)\); then the exceptional unweighted mass is \(o(h)\) since the leading exponent is \(-c(K-1)L\). The logarithm of the weighted prefactor is \((c+o(1))L\), so \(b>1+c\) suffices. Take, for example, \(c=\epsilon/2\) and any \(K>1+2/\epsilon\).

This constrains how much of a proposed flat tangent can be hidden by denominator reduction even far below the known independently marked prime band. It does not control cancellations below the chosen cutoff or prove the required signed landing discrepancy. Erdős #50 is not solved.
