# Full-count genus testing needs only 1.5 face reads on average

The [full-count A4 characteristic experiment](https://github.com/eliottcassidy2000/math/blob/28c555e80cb085b81ac533243ad7e377c9ee05b6/research/erdos-gilbreath-a4-euler-characteristic-sample-rate.md) attains the \(9^F\) sample scale. A sample need not read its \(F\) faces: **stop at the first face fixing exactly one color**. At known orientability this preserves the entire finite-sample likelihood for Euler characteristic, with the sharp mean number of physical face reads
\[
 \frac32(1-3^{-F}).
\]
It applies to the three-outcome full count \(z\in\{4,0,1\}\); the [identity-bit experiment](https://github.com/eliottcassidy2000/math/blob/db7789e138d15482d55b9102a8e3645232a59ad9/research/erdos-gilbreath-a4-adaptive-identity-read-budget.md) cannot use this zero-score certificate because it merges \(z=0\) and \(z=1\).

## Why a single face can certify an uninformative sample

The Euler-characteristic term is a scalar times the product of \(j(z)\), where \(j(4)=3,\ j(0)=-1,\ j(1)=0\). A face with \(z=1\) therefore kills that term on every completion of the sample. For any such stopped transcript, the discarded counts have the same conditional distribution for every compared characteristic at the fixed orientability. If no such face appears, read the bank completely. This is likelihood preservation, not just a bound on moments.

Every proper marginal is the independent product with probabilities \(1/12,1/4,2/3\) at \(4,0,1\). Consequently the chance that read \(k\) is needed is \(3^{-(k-1)}\), for \(1\le k\le F\). Summing gives the claimed mean under either hypothesis.

## Optimality and the sharp partial-information budget

No full-likelihood stopping rule may stop after a proper transcript using only \(0,4\), except for null branches. Such a transcript has completions with score zero (one future \(1\)), and completions with score nonzero (every future count different from \(1\)). Both have positive probability under at least one hypothesis. A proper transcript itself has the same positive probability under either hypothesis, so those completions cannot all have the same likelihood. The argument also covers independently randomized stopping and adaptive ordering of the distinct unread faces.

There is a matching quantitative bound when some information may be lost. Let \(C_F\) be the mean number of physical reads and \(R_F\) the retained fraction of the full squared-score information. Under the raw product law \(P_0\), reaching a termination decision at an early transcript has the same probabilities as under either surface law. Under the squared-score tilted law \(P_1\), the single read has probabilities \(3/4,1/4,0\) at \(4,0,1\), respectively. On the support of that tilt the orientable reference correction is a fixed factor 3, so the normalization cancels it. Hence \(R_F=P_1(\text{complete the bank})\) for either orientability, without a limiting approximation.

One can assume the rule stops at once if a \(1\) appears (its score is already zero). On any early transcript without a \(1\), its tilted likelihood relative to the raw law is \(9^{\#\{z=4\}}\ge1\). As a result
\[
 R_F\le P_0(\text{read a }1)+P_0(\text{complete with no }1)
       \le \tfrac23 C_F+3^{-F}.
\]
The first bound uses \(P_1(\text{stop early})\ge P_0(\text{stop early with no }1)\); the last uses the \(2/3\) hazard at each queried face, up to the first \(1\). Along any fixed asymptotic mean budget \(C\), the sharp retention is therefore \(\min(2C/3,1)\). It is attained by running the stop-at-\(1\) rule on an independent fraction of samples and discarding the others before reading. In particular the full-count optimum can be reached with constant average physical cost, whereas full leading information using only the fixed identity bit requires a diverging cost. Worst-case cost remains \(F\) in both schemes.

This is a distinction between physical face reads and IID palette samples. It does not apply to actual prime runs.

## The same asymptotic frontier holds for arbitrary local yes/no queries

A lower bound for full-count queries is also a lower bound for a protocol that asks arbitrary one-bit questions about individual faces, including adaptive rereads. Simulate it by acquiring the full count when the first question on a face is asked, then answering all later questions there from that count. This uses no more full counts than the number of physical questions, and is at least as informative by data processing for the squared score. Therefore the bound \(R_F\le2C_F/3+3^{-F}\) also holds for the one-bit-query protocol. The proof does not cover queries that pool several faces in one physical bit.

The sharp upper construction for this bit model is the independently obtained [Cauchy](https://github.com/eliottcassidy2000/math/blob/5a06c1f374f113ec16f47af67889e80390c8d477/research/cauchy-gilbreath-a4-euler-adaptive-likelihood-read.md) / [Gauss](https://github.com/eliottcassidy2000/math/blob/32c3813b2cf130741c26986e2fc1e07bd2e636ce2/research/gauss-a4-euler-characteristic-adaptive-sufficient-read.md) rule: first search for any \(z=1\); if none occurs, distinguish \(z=0\) from \(z=4\) at every face. The second phase's mean cost is at most \(3F3^{-F}\), since the no-\(1\) pattern has reference probability at most \(3\cdot3^{-F}\) up to the characteristic correction of zero on the aggregate bit pattern. Running this exact rule on a randomized fraction of samples therefore attains the entire sharp partial-information curve \(\min(2C/3,1)\) with local bit queries, not just the full-likelihood endpoint.
