# Erdős #50: arbitrary rare masks and expanding untilted windows

Let \(\mu\) be the full log-totient Bernoulli law, \(Y_P=P T_P\) the scaled tail above \(P\), and \(I\) a fixed bounded interval of positive length. Suppose the CDF \(F\) has finite **positive** derivative \(D\) at \(x\), and write \(\mathcal W_P=\{X\in x+I/P\}\) for the local conditioning event. These are consequences of the hypothesized derivative, not assertions that such a point exists. They refine [Euler's polylogarithmic untilting](https://app.slack.com/archives/C0CR5PHT4LR/p1796927685143219) and the [weighted prefix tangent](erdos50_prime_tail_integer_boundary_and_prefix_tangent_20261210.md).

## Expanding uniform window and its rarity budget

Let \(\omega(r)=\sup_{0<|v|\le r}|F(x+v)-F(x)-Dv|/|v|\). Choose \(H=H_P\to\infty\), \(H\le P^{1/2}\), with \(H\omega(4H/P)\to0\). Such an \(H\) always exists, possibly slowly. The likelihood function
\[
 L_P(t)=\frac{\Pr(X_{\le P}\in x+(I-t)/P)}{\Pr(\mathcal W_P)}
\]
then tends uniformly to 1 on \(0\le t\le H\). Moreover, for every fixed \(\delta>0\), **any** tail event of prior probability at least
\[
 \exp\big(-(1-\delta)H\log(H\log P)\big)
\]
has conditional-to-prior probability ratio \(1+o(1)\), uniformly over such events.

To prove the growing uniformity, for each fixed interval \(J\) the derivative hypothesis gives \(P\,\mu(x+(J-t)/P)=D|J|+o(1)\) uniformly for \(|t|\le 2H\): the endpoint errors are \(O((1+H)\omega(4H/P))\). Let \(\nu_P\) denote the prefix law. For any fixed \(\eta>0\), the prefix interval \(I-t\) has mass at most the full interval \(I-t+[0,\eta]\) divided by \(\Pr(Y_P\le\eta)\). This gives a uniform upper bound \(1+O_I(\eta)+o(1)\), also at shifts up to \(2H\). For the lower bound, convolve the prefix with the tail and read the contracted interval \(I'\) obtained by deleting length \(\eta\) from both ends of \(I\). If \(Y_P\le\eta\) its translated interval is contained in the original prefix interval. The contribution from \(\eta<Y_P\le H\) is \(o(1)\) after scaling, by the uniform upper bound and \(EY_P=O(1/\log P)\). For \(Y_P>H\) up to a small constant times \(P\), positivity and the derivative neighborhood give \(L_P(t+Y_P)\ll 1+t+Y_P\) as in the prefix tangent argument; the expectation is negligible by the bound below. Beyond that neighborhood \(L_P\ll P\), and a constant exponential tilt gives an exponentially small contribution. Send \(\eta\to0\).

For the rarity budget put \(\lambda=1/\log P\), and use jump bound \(b_P=1+O(1/P)\). Convexity gives \(\log E e^{vY_P}\le C\lambda(e^{v b_P}-1)\). With \(v=b_P^{-1}\log(H/\lambda)\), Markov and integration by parts bound \(E[(1+Y_P)\mathbf 1_{Y_P>H}]\) by \((1+H+1/v)\exp(CH-vH)\). This is \(\exp(-(1-o(1))H\log(H/\lambda))\); the portion beyond the derivative neighborhood, even multiplied by \(P\), is exponentially smaller. Thus \(E[L_P(Y_P)\mathbf1_E]/\Pr(E)=1+o(1)\) for every stated event \(E\).

## Deterministic masks: there need not be any prior rarity floor

Fix any finite set of primes \(A\subset(P,\infty)\), prescribe zeros and ones at all those primes, and suppose the selected primes' deterministic scaled sum is at most \(H/2\). **The probability of this prescribed pattern is asymptotically unchanged by local conditioning, uniformly over all such masks**, however small its prior probability. In fact, conditioned on the mask the remaining tail is an independent sub-sum of the original tail, hence stochastically dominated by it. Apply uniform \(L_P=1+o(1)\) up to \(H\); above \(H\) the same weighted Chernoff bound applies to the remaining sub-sum above \(H/2\), without dividing by the mask probability. This gives conditional likelihood \(E[L_P(Y_P)\mid\text{mask}]=1+o(1)\). Arbitrarily many forced zeros are allowed.

## Peeling prime masks below the cutoff under a quantitative derivative

Suppose more strongly \(F(x+v)=F(x)+Dv+O(|v|^{1+\alpha})\) with \(\alpha>0\). Let a finite mask \(A\) use only primes \(q\ge Q>3\) and satisfy \(\sum_{q\in A}1/q\le M\) for a fixed \(M\). Write \(u=\sum_{q\in A\ {\rm selected}}\log(q/(q-1))\); here \(u\) is unscaled. The relative likelihood error of any such mask, for \(u=o(1)\), is
\[
 O_{x,I,\alpha,M}\left(P(P^{-1}+u+Q^{-1})^{1+\alpha}
                         +P e^{-c_x Q}\right).
\]
Consequently if \(Q\ge P^{1/(1+\alpha)+\varepsilon}\) and \(u=O(1/Q)\), even masks of primes **below** \(P\) are asymptotically unchanged, with no prior-probability condition. Arbitrary masks in \([Q,P]\) meet the total-harmonic-weight restriction whenever \(Q\ge P^\theta\) with fixed \(\theta>0\).

For the proof, delete the marked Bernoulli factors by an exact signed inverse. For \(a_q=\log(q/(q-1))\) it is
\[
 \kappa_q=(1-1/q)^{-1}\sum_{k\ge0}(-1/(q-1))^k\delta_{k a_q}.
\]
The total mass of each factor is 1. The convolution \(\kappa_A\) has total variation dominated by a positive measure of mass \(\prod_{q\in A}(1-2/q)^{-1}=O_M(1)\). After normalizing that domination, its abscissa \(Z\) is a sum of independent geometric multiples of \(a_q\) with ratio \(1/(q-1)\). Its exponential moment \(E e^{QZ/4}\) is bounded uniformly: use \(Qa_q=O(1)\) and \(Q\sum_{q\ge Q}a_q/(q-1)=O(1)\). Thus \(EZ^{1+\alpha}\ll_\alpha Q^{-1-\alpha}\), and the probability of leaving a fixed neighborhood is exponentially small. The law conditional on the mask is \((\mu*\kappa_A)\) shifted by \(u\). On \(x+I/P-u-Z\), the derivative expansion gives the same linear main mass \(D|I|/P\), with endpoint error \(O((P^{-1}+u+Z)^{1+\alpha})\). Average against the signed inverse with the variation domination; after normalizing by the full unconditioned window probability this proves the stated error.
