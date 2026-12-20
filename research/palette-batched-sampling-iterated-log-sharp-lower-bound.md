# Batched palette sampling has the sharp iterated-log overhead

[Euler's capped screening procedure](https://github.com/eliottcassidy2000/math/commit/4ac354ee57b3ef85189586e963a49e9909e76a55) gives an iterated-log upper bound at a fixed number of sampling batches. A stopped likelihood argument gives the matching lower bound even when the banks are arbitrary. Let \(M\) be the number of degree-\(d\) classes, \(d=4\) or \(5\), and let \(\tau=p^{4(d-1)D+2}\) as in [the one-draw information calculation](https://github.com/eliottcassidy2000/math/commit/8d7425f1dd2ce8d0292e2545e7b70eddd70e20e8). For fixed \(t\ge1\), the worst-case deterministic cap for \(t\) batches with per-class error at most \(0<\varepsilon\le1/3\) is
\[
 \Theta_{d,t}\!\left(M\tau\bigl(\log^{(t)}M+\log(1/\varepsilon)\bigr)\right)
\]
as \(M\) grows. A batch fixes all its banks before seeing any of its answers. This prices physical pass/fail draws, not the named-generator count of an exact probability oracle.

## Lower bound: stop the likelihood at batch boundaries

Use the fictitious generic-baseline experiment \(P_*\) for the same algorithm, including any private randomization. Write \(P_i\) for its transcript law under candidate \(i\). Each allowed draw has
\(\sum_i D(P_i^{\mathrm{draw}}\Vert P_*^{\mathrm{draw}})\le C_d/\tau\), uniformly in the bank. Suppose the total draw cap is \(T\) and put \(b=T/(M\tau)\). Pad with dummy draws if necessary. Let \(L_{i,j}\) be the likelihood ratio of the \(P_i\) transcript to \(P_*\) through batch \(j\). Let \(I\) be a uniformly sampled true candidate and, conditional on it, sample the transcript from \(P_I\).

At a given prebatch history \(h\), the conditional bank schedule of the next batch is fixed; include any new algorithm seed in this history since it has the same law under all candidates. For the conditional log-likelihood increment \(Z_{i,j}\) under \(P_i\) its expectation is a conditional KL \(D_i(h)\). Thus \(\sum_iD_i(h)\le C_d T/\tau\), by summing the one-draw bounds along the whole predeclared batch. Moreover
\[
 \mathbb E_i[(Z_{i,j})_+\mid h]\le D_i(h)+1/e .
\]
Indeed the negative part of the log ratio under the true conditional law has expectation at most \(1/e\), since \(u\log(1/u)\le1/e\) for \(0<u\le1\), integrating under the null.

For any \(u\ge0\), use the preceding-history likelihood to change measure only on the event \(L_{I,j-1}\le e^u\). The expectation of the positive increment times that event is at most
\[
 \frac1M\,\mathbb E_*\sum_{i:\,L_{i,j-1}\le e^u} L_{i,j-1}D_i(h)+1/e
 \ \le\ C_d b e^u+1/e .
\]
This bounds the actual true-class mixture, not a posterior average under the null. Start at \(u_0=0\) and set \(u_j=u_{j-1}+C_t'(b e^{u_{j-1}}+1)\) with a large constant depending on \(d,t\). Markov bounds by \(1/(10t)\) the probability of crossing the next cutoff on a history below the previous cutoff. First crossing and a union bound show \(\Pr(L_{I,t}>e^{u_t})\le1/10\).

On the complementary event the probability that the algorithm correctly reports \(I\) is bounded by
\[
 \frac1M\mathbb E_*\sum_{i:L_{i,t}\le e^{u_t}}L_{i,t}\mathbf 1_{\{\mathrm{output}=i\}}\le e^{u_t}/M.
\]
A uniform success guarantee of at least \(2/3\) therefore requires \(u_t\ge\log M-O(1)\). The recursion gives \(u_j\le \exp^{(j-1)}(C_{d,t}(1+b))\) for \(1\le j\le t\) (with \(\exp^{(0)}(x)=x\)); absorb the linear prefactor at each of the finitely many steps by enlarging the constant. Inversion gives \(b\gg_{d,t}\log^{(t)}M\). The unrestricted-feedback [null-to-class lower bound](https://github.com/eliottcassidy2000/math/commit/8d7425f1dd2ce8d0292e2545e7b70eddd70e20e8) independently gives \(b\gg_d\log(1/\varepsilon)\). The maximum is within two of their sum, yielding the claimed lower bound. This argument uses no structure of individual palette banks beyond the one-draw aggregate KL estimate.

## Upper bound with the same confidence dependence

Use singleton banks, whose two errors are at most \(\rho\) after \(O_d(\tau\log(1/\rho))\) draws. The one-batch procedure applies the union bound with \(\rho=\varepsilon/M\). Inductively, for \(t>1\) put \(B=\log^{(t-1)}M\) for large \(M\), and first screen all classes at \(\rho=c\varepsilon/B\) with \(c\) small. Drop every candidate failing its threshold, and abort if more than \(1+\lceil 2M/B\rceil\) survive. Markov applied to false survivors, and the true-class miss bound, together cost no more than \(\varepsilon/2\) after choosing \(c\). On a good outcome use a fresh \((t-1)\)-batch procedure with error \(\varepsilon/2\) on the capped list. The first cost is \(O_d(M\tau(\log B+\log(1/\varepsilon)))\); the remaining budget is \(O_{d,t}((M/B)\tau(B+\log(1/\varepsilon)))\). These add to the claimed order. Small bounded lists can be finished by the one-batch procedure; they do not affect the asymptotic. The cap remains deterministic on every history.

## Atlas transfers

- [Named broadcast thinning](https://github.com/eliottcassidy2000/math/commit/6a03332b888f2f715b7eeb404d0128e29281022e) separates the observer's current evidence from the latent label. Here the cutoff is on the likelihood of the actual label, not on a guessed survivor set.
- [Joint shadow surplus](https://github.com/eliottcassidy2000/math/commit/23701cc2fe947ab11f8b168e3f2cea5a05d07edb) charges shared resources before forgetting names. The sum over class information budgets is taken at one common history before change of measure.
- [Physical access versus reply history](https://github.com/eliottcassidy2000/math/commit/2fed35df560b77b572bc8b4c0a8b9b4f33392991) distinguishes an allowed response-dependent read from a predeclared block. The KL bound is paid through an entire such block before a new likelihood cutoff is permitted.

This is a finite sampling result, not a prime-adjacency or arithmetic descent estimate.
