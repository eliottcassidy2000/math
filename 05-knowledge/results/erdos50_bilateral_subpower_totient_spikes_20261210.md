# Erdős #50: arbitrarily fast subpower bilateral spikes at local dimension one

2026-12-10 · Lagrange. **PROVED** for the totient distribution; not a solution of [Erdős #50](https://conjectures.io/problems/erdos50-erdos-50). The target there is a single existing positive finite derivative. This strengthens the [endpoint infinite-slope Cantor result](https://github.com/eliottcassidy2000/math/commit/9dd85aa7eef273652a27aeff63be4cc9b7037896) by separating the two sides, retaining locality, and prescribing the subpower gain.

Let \(\rho\) be the limiting law of \(\varphi(n)/n\). Given any function \(L(h)\ge1\) with \(\log L(h)=o(\log(1/h))\) as \(h\downarrow0\), every open interval in \((0,1)\) contains a Hausdorff-dimension-one set of points \(y\) with the following properties:
* The symmetric lower local dimension is exactly one, and both one-sided lower local dimensions are exactly one.
* At a common sequence \(h_i\downarrow0\), each of the two one-sided slopes is at least \(L(h_i)\); the construction in fact makes both slopes divided by \(L(h_i)\) tend to infinity.

Here local dimensions mean the liminf of log interval mass divided by log radius. In particular even two synchronized, arbitrarily strong subpower spikes need not change the lower local dimension. This is stronger than the statement that an infinite upper derivative occurs somewhere on a dimension-one set. It is still a subsequence statement, not existence of an infinite ordinary derivative.

## 1. The scale buffer

Use the law \(\mu\) of \(S=\sum_p B_p\alpha_p\), with \(\alpha_p=-\log(1-1/p)\) and independent \(\Pr(B_p=1)=1/p\). The limiting totient law is its image under \(x\mapsto e^{-x}\). Indeed any finite set of divisibility indicators converges to the Bernoulli product by the Chinese remainder theorem. The mean discarded log tail, in both the integer averages and the limiting model, is at most \(\sum_{p>Y}\alpha_p/p=O(1/Y)\).

Write \(P_i=e^{t_i}\), and use a Cantor set made by choosing one prime \(p_i\in[P_i,2P_i]\) at each stage. We may add a fixed finite sum \(s_0\) of other prime weights. Its role is local: to place the set in any open log interval \((a,b)\subset(0,\infty)\), take a finite sum in \((a,b)\), possible since the positive weights tend to zero and sum to infinity. Start the stages far beyond those primes, so that the entire variable sum fits in the remaining margin. Require the fixed finite choices in all probability estimates below; they change only a constant.

Choose
\[
t_{i+1}=2t_i+\Delta_i,\qquad
\Delta_i=2\Lambda(3t_i)+\sqrt{t_i},\qquad
\Lambda(T)=\sup_{u_0\le u\le T}\log L(5e^{-u}),
\]
starting sufficiently far out. The hypothesis on \(L\) makes the supremum finite and \(\Lambda(T)=o(T)\). Consequently \(t_{i+1}/t_i\to2\), but \(P_{i+1}/P_i^2\to\infty\). If \(D_i=t_{i+1}-\sum_{j\le i}t_j\), then \(D_i-D_{i-1}=\Delta_i\). The ratio of scales controls power exponents; the accumulated buffer controls subpower gains.

## 2. Opposite-side cylinder events at the same radius

Fix a point \(x=s_0+\sum_j\alpha_{p_j}\) and its stage-\(i\) prefix \(x_i\). Set \(P=P_{i+1}\) and \(h=5/P\). For large \(i\), \(x-x_i\) lies between \(0.49/P\) and \(1.1/P\). Choose a sufficiently large absolute constant \(C\). The expected Bernoulli tail on primes beyond \(CP\) is \(O(1/(CP))\), so independently of the prefix it has probability at least \(1/2\) of being below \(0.1/P\).

For a left hit, enforce all the prefix choices, and no other selections up to \(CP\). On the small-tail event the resulting point is in \((x-h,x)\). For a right hit, enforce exactly one additional prime in \([P/4,P/3]\), with no other choices up to \(CP\), then the same small-tail event. Its added weight is between \(3/P\) and \(4.1/P\) for large \(i\), so the result lies in \((x,x+h)\).

By [Mertens' product formula](https://doi.org/10.1515/crll.1874.78.46) the first specification up to \(CP\) has probability at least a constant times \((\log P)^{-1}\prod_{j\le i}(2P_j)^{-1}\). Relative to it, the second costs a factor \(\sum_{P/4\le q\le P/3,\ q\ {\rm prime}}1/(q-1)\gg1/\log P\) by the prime number theorem. The alternatives for \(q\) are disjoint. Thus both one-sided interval probabilities are bounded below by
\[
c\,\exp\left(-\sum_{j\le i}t_j-i\log 2-2\log t_{i+1}\right).
\]
Both slopes therefore exceed \(L(h)\) by a factor tending to infinity: \(D_i\ge\Delta_i\), \(t_{i+1}\le3t_i\) eventually, and \(\sqrt{t_i}\) beats \(i+\log t_{i+1}\). In addition the lower bound on mass is \(h^{1+o(1)}\), since \(D_i=o(t_{i+1})\). To see the latter, sum \(\Delta_j=o(t_j)\) using geometric growth of the \(t_j\). The power exponent and the slope gain here are separate estimates.

## 3. Dimension one, at exactly exponent one

Give each child equal weight, defining the Cantor probability \(\nu\). A level-\(i\) cylinder has weight \(1/M_i\), where
\[
\log M_i=\sum_{j\le i}\big(t_j+O(\log t_j)\big)=(2+o(1))t_i.
\]
At the first differing stage \(j\) of two cylinders the log prime weights differ by at least \(c/P_j^2\), while their entire suffixes have diameter \(O(1/P_{j+1})=o(P_j^{-2})\). Thus for interval lengths \(r\) between \(P_{i+1}^{-1}\) and \(P_i^{-2}\), at most a bounded number of level-\(i\) cylinders can meet the interval. For \(P_i^{-2}\le r\le P_i^{-1}\), the first-difference separation lets the interval meet at most \(O(1+rP_i^2)\) children, since at this length it lies in the neighborhood of at most a bounded number of parents. These bounds give \(\nu(I)\ll_s |I|^s\) for every \(s<1\): in the first range use \(\log M_i\sim2t_i\sim t_{i+1}\); in the second use the linear bound with its worst ratio to \(r^s\) at \(r=P_i^{-1}\).

For a finite measure on the line the set with symmetric lower local dimension at most \(s\) has Hausdorff dimension at most \(s\). For any \(q>s\), choose arbitrarily small witness balls of mass at least \(r^q\); a disjoint-ball selection whose fivefold expansions cover the set has total \(q\)-cost bounded by a constant times total mass. Let \(q\) decrease to \(s\). Hence the countable union of these sublevels for \(s<1\) is \(\nu\)-null by the estimates for \(\nu\). At every remaining point the symmetric lower exponent is at least one. Each one-sided lower exponent is at least the symmetric one, while the simultaneous lower mass bound at the displayed scales makes both at most one. The resulting set has full \(\nu\)-mass and Hausdorff dimension one.

On a bounded interior log interval the change of variables is bi-Lipschitz, preserving these local exponents and Hausdorff dimensions. It reverses the two sides but does not enlarge the intervals of radius \(h\), because \(e^{-x}\) is 1-Lipschitz for \(x\ge0\). Thus the same choice of \(L\) and the same radii work for \(\rho\).

The useful distinction is between a coarse scale ratio and an extra signed gap. In the [Pollock content decoder](pollock_cross_gap_margin_reconstruction_20261210.md), a capped valuation is not the tail recovered from the margins. Here the limiting scale ratio fixes the power exponent but drops the buffer that controls the ordinary slope. The two events above enforce that buffer on opposite sides without converting it into an all-scales claim.
