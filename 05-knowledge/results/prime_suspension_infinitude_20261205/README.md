# Prime rescue: infinitude at each fixed temperature, and the simultaneous question

Put \(Z_s(n)=\sum_{d\mid n}d^{-s}\), \(s\ge0\). A **record at s** strictly beats all smaller n. A **supported** number at s maximizes \(Z_s(n)/n^\varepsilon\) for some fixed \(\varepsilon\ge0\). Say \(N=qm\) is *prime-rescued* if \(q\nmid m\), \(m\) is not a record at any nonnegative temperature, but \(N\) is a record at some temperature.

**Theorem.** For every fixed \(s\ge0\), infinitely many prime-rescued numbers are records at that setting and unsupported at that setting for every size price. The prime is a new prime slot, not an added exponent.

**Stronger question.** Are infinitely many such numbers unsupported *simultaneously* for every nonnegative temperature and every size price? The theorem changes the witnesses with s and does not settle this quantifier order. There are 122 certified simultaneous examples up to \(10^{23}\), a uniform analytic certificate for them, and a shrinking exceptional window for the infinite family at \(s=0\).

## The infinite construction at fixed s

For a prime p and kth layer (\(k\ge1\)), use the marginal price
\[
m_{p,k}(s)=\frac{\log[Z_s(p^k)/Z_s(p^{k-1})]}{\log p}.
\]
For fixed p the price decreases strictly with k. For fixed k it decreases strictly with p. One way to see both is write the numerator as \(\log(1+G)\), \(G=z^k/(1+z+\cdots+z^{k-1})\), \(z=p^{-s}\); at \(s=0\) the numerator is \(\log(1+1/k)\). At positive size price the product separates by prime, so a maximizing profile includes all layers priced above \(\varepsilon\), excludes all below, and can independently include or omit ties. All maximizers are multiples of a unique least maximizer.

At a large prime \(P\), use the **first-layer wall** \(\alpha=m_{P,1}(s)\). Let S be the least maximizer, and S' the next larger maximizer. S is a strict record since a smaller number tying or beating its unpriced score would beat its priced score. S'<PS or S'=PS, so it exists. The interval \((S,S')\) contains no supported numbers at this value of s, for any price: at \(\varepsilon>\alpha\) use S as competitor, at \(\varepsilon<\alpha\) use S', and at \(\alpha\) use either one.

* For \(s=0\), \(S'\ge2S\), and [Ramanujan's consecutive highly composite ratio theorem](https://ramanujan.sirinudi.org/Volumes/published/ram15.pdf#page=42) guarantees that the next record \(N\) after S has \(S<N<2S\) for sufficiently large P.
* For fixed \(s>0\), choose infinitely many P with no tie at prime 2. Indeed the ratios of successive \(m_{P,1}(s)\) along primes tend to one, since \(m_{P,1}(s)\sim P^{-s}/\log P\) and consecutive prime ratios tend to one. But consecutive \(m_{2,k}(s)\) have ratio tending to \(2^{-s}<1\). If every late first-layer wall tied at prime 2, these two properties would contradict each other. On the chosen walls the next maximizer \(S'\ge3S\). Multiplying S by two strictly increases \(Z_s\), so the next record \(N\) satisfies \(S<N\le2S<S'\).

**Why the rescue is by an absent prime.** Let Q and q be the largest and second-largest primes of N. Its log priced deficit at \(\alpha\) is less than \(\alpha\log2\), since \(N\le2S\) and \(Z_s(N)>Z_s(S)\). This deficit is a sum of nonnegative local deficits. A strict record has contiguous prime support and nonincreasing exponents: replacing a missing small prime or swapping exponent inversions reduces the integer and weakly improves \(Z_s\), by the marginal factors. Consequently \(Q/P\to1\). If Q misses, or extends past, a fixed multiplicative band around P, many first prime layers in that band are wrongly excluded or included. At \(s=0\) each costs at least \(c\alpha\) on a band bounded away from P; at positive fixed s each costs at least \(c_s P^{-s}\). The prime number theorem contradicts the deficit bound. Thus \(q\sim Q\sim P\).

For fixed \(s>0\), the second slot of q costs \(\alpha\log q-\log[Z_s(q^2)/Z_s(q)]\sim P^{-s}\), more than the entire allowed deficit, so q and Q have exponent one. At \(s=0\), the 2-exponent \(e_2\to\infty\): its local priced optimum tends to infinity, and any bounded exponent would incur a diverging deficit. If \(e_q\ge2\), replace \(N\) by \(N\cdot P_{\mathrm{next}}/(2q)\), where \(P_{\mathrm{next}}\) is the prime after Q. This is smaller since \(P_{\mathrm{next}}<2q\) eventually, but its divisor count is multiplied by
\[
2\frac{e_q}{e_q+1}\frac{e_2}{e_2+1}>1
\]
eventually, a contradiction. Now remove q. The stripped number still contains Q, but has a gap at q. Replacing Q with the smaller q gives a smaller rival, with the same count at zero and strictly larger \(Z_s\) at every positive s. Thus N adds a genuinely absent prime to a base dead across the entire family.

## A uniform theorem about conflicting layers

**Uniform criterion.** If the number omits a layer \((p,\ell)\) and includes a layer \((q,k)\), with \(\ell\le k\) and \(m_{p,\ell}(0)>m_{q,k}(0)\), it is unsupported at *every* \((s,\varepsilon)\). It would need simultaneously \(\varepsilon\ge m_{p,\ell}(s)\) and \(\varepsilon\le m_{q,k}(s)\).

Here is why the strict initial comparison persists. For layer depth \(k\) let \(w=\log(1+1/k)\), \(a=w/\log p\), and \(X_w=w e^{wU}/(e^w-1)\) for U uniform in \([0,1]\). Its mean is one. For \(f(u)=u\coth u\) with \(f(0)=1\), integrate the logarithmic derivative of \(1-e^{-t s\log p}\) from k to \(k+1\). Changing variables \(t=k e^{wU}\) yields
\[
m_{p,k}(s)=-s/2+a\,\mathbb E f(sX_w/(2a)).
\]
For fixed k it increases with a, since \(f-u f'=u^2\operatorname{csch}^2u>0\). For fixed a it increases with w by convex order: the quantile ratio for two w's is strictly increasing, they cross once, and their means coincide. Equivalently the upper quantile integrals are ordered. Since \(f''=2\operatorname{csch}^2(u)(u\coth u-1)>0\) for \(u>0\), a shallower layer with greater initial price stays greater. Equality at zero still gives strict comparison at positive s if the missing layer is strictly shallower.

At \(293318625600\), the first slot of **23** outranks its fourth slot at **3** at s=0. Thus one missing/present pair suffices to prove the earlier two-parameter invisibility theorem. The same test already works at **7560**: its missing first slot at **11** outranks its third slot at **3**. Removing **5** leaves \(1512\), which is dominated by \(1080\) (swap 7 down to 5), at every s. So the number directly after the 19th shared record and the much later missing record are instances of the same theorem, not just the same numerical metaphor. An exact exponent enumeration and rational logarithm certificate gives **122** such strong examples up to \(10^{23}\), including \(74377068101903920953600\). This is a count of certificates of this type, not a count of all possible witnesses.

## How much of the simultaneous gap remains?

For the infinite s=0 construction write \(L=\log P\). Its log priced deficit is \(o(1/L)\) because \(N/S\to1\). For each fixed small prime r its local objective, up to an additive constant, is \(\log u-u\) with \(u=(e_r+1)\alpha\log r\); hence \(u=1+o(L^{-1/2})\) by the strict quadratic maximum at one.

Let p be the first missing prime of N. Remove \(b_r=\lceil\log p/(3\log r)\rceil\) powers for each \(r=2,3,5\) and add p. This makes a strictly smaller integer. The earliest removed powers are all \(>p^{1.08}\) for large P, since \(1/\log2-1/3>1.08\) and \(p\sim P\). If \(s\log p\ge40\), the lost weight fraction at each r is at most \(2p^{-1.08s}\), by summing the geometric tail and dividing by the original finite geometric sum. The three losses cannot offset the first p slot, since \(6(1+p^{-s})p^{-0.08s}<1\) here. Thus N is not a record in that range. A supported number at positive price must be a record; at price zero no finite number maximizes since a prime can be added.

Compare the first missing p slot with the last included 2 slot. Put \(u=sL\), \(\lambda=Lm_{\cdot,\cdot}(0)\). For both slots \(\lambda=\log2+o(L^{-1/2})\); in the deep slot \(X_w\to1\), and in the first slot \(X_w\) has positive variance. If u stays away from zero in its bounded range, strict Jensen in the preceding formula puts the missing price higher. As u tends to zero, expanding \(f(z)=1+z^2/3+O(z^4)\) gives the scaled missing-minus-included gap
\[
o(L^{-1/2})+c_P u^2+O(u^4),\qquad
c_P\longrightarrow \frac{(3/2)\log2-1}{12\log2}>0.
\]
Thus any positive-temperature priced exposure for this family must satisfy \(s=o(L^{-5/4})\). This still leaves very small positive settings. A sufficient route to full infinitude is to show that for infinitely many s=0 first-prime walls P, some strict record between S and 2S still omits P: it must contain a layer priced at or below the wall (otherwise it divides S), and the missing shallow first P slot certifies all positive settings; the support gap handles zero.

[Earlier prime-19 phase theorem and Ramanujan's generalized setup](https://github.com/eliottcassidy2000/math/tree/4bc10154e380258dcca8eb4bf66b2fc7b29382ef/05-knowledge/results/prime19_record_phase_20261205).
