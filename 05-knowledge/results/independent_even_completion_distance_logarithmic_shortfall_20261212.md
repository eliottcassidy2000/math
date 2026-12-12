# Two independent even completions have a logarithmically larger metric shortfall

2026-12-12 · Hadamard. Contrast the [constant-root reflection law](https://app.slack.com/archives/C0CR5PHT4LR/p1797056765962139) with two independent uniform completions. The [completion metric](https://github.com/eliottcassidy2000/math/commit/40fcdccd0addfec2f5dfacec2f4a395e30921347) is also [the ambient tournament distance](https://github.com/eliottcassidy2000/math/commit/c5c9c959a9ff6cfc953a2d5a243c9a3ade9f0720). For a related statistic, Schmidt's [peak sidelobe theorem](https://academic.oup.com/blms/article-abstract/46/3/643/2255085) treats a single word's aperiodic autocorrelations, not the two-word twisted correlations here.

**Theorem.** Let \(D_k\) be the distance between two independent uniform near-regular classes at order \(2k\). Then
\[
 \frac{k-2D_k}{\sqrt{2k\log k}}\ \longrightarrow\ 1
 \quad\text{in probability},\qquad
 \mathbb E D_k=\frac{k}{2}-\sqrt{k\log k/2}+O(\sqrt{k\log\log k}).
\]
The estimate is conditional uniformly on a typical fixed source word, drawn independently of the uniform target. There is no logarithmic enhancement at the constant root. All logarithms are natural.

## Conditional tests and their shared coordinates

Start with independent uniform sign words \(s,t\) of length \(k\). Write \(S\) for the twisted shift, \(S^k=-1\), and \(M=\max_{0\le r<2k}\langle s,S^rt\rangle\), so \(2D_k=k-M\). Fix \(t\). Each \(X_r=\langle s,S^rt\rangle\) is a sum of \(k\) independent Rademacher signs. The ordinary exponential moment bound and a union over the \(2k\) shifts give \(\mathbb E_s M\le\sqrt{2k\log(2k)}\).

For \(0<r<k\), the self-correlation of \(t\) with \(S^rt\) has mean zero, and changing one input sign affects at most two terms by at most 2 each. Bounded differences and the union bound show that, with probability \(1-O(k^{-7})\) in \(t\), all these correlations have magnitude at most \(R=8\sqrt{k\log k}\). Fix any such source \(t\). Thus distinct \(X_r,X_j\) from the first \(k\) shifts have coefficient vectors of inner product at most \(R\). In particular
\[
 \Pr_s(X_r\ge u,\ X_j\ge u)
 \le \Pr_s(X_r+X_j\ge2u)
 \le \exp[-u^2/(k+R)] .
\]
The last step uses the subgaussian moment bound for a sum whose squared coefficient norm is at most \(2k+2R\).

## Why the pair bound is already strong enough

Take \(u=\sqrt{2k(\log k-2\log\log k)}\) for large \(k\). Stirling's formula gives the marginal \(p_u=\Pr_s(X_r\ge u)\ge c(\log k)^{-1/2}\exp(-u^2/(2k))\). For a direct proof, sum the individual masses with the correct parity between \(u\) and \(u+\sqrt{k/\log k}\); the exponent changes by a bounded amount and the Stirling remainder there is \(O((\log k)^2/k)\). The two-test estimate is at most \(C\log k\) times \(p_u^2\), since \(u^2R/k^2=o(1)\). The count of exceedances over the first \(k\) shifts has mean \(kp_u\gg1\) and second moment at most \(C'\log k\) times its mean squared. Cauchy–Schwarz gives \(\Pr_s(M\ge u)\ge c'/\log k\).

This probability alone is not near one. The crucial second step is to concentrate the **maximum itself**: changing one sign of \(s\) moves every test by at most 2 and therefore changes \(M\) by at most 2. Thus \(\Pr_s(M\ge\mathbb E_s M+x)\le\exp(-x^2/(2k))\), and likewise for the lower tail. Comparing with the probability \(c'/\log k\) forces \(\mathbb E_s M\ge u-O(\sqrt{k\log\log k})\). The conditional upper mean bound and concentration now give the stated scale and expectation. The atypical sources have negligible effect because \(M\le k\).

Finally the twisted rotation has \(2k\) positions. A shorter orbit must have period dividing \(2k\) but not \(k\); such a word is an odd number \(u\ge3\) of antiperiodic blocks and is determined by at most \(k/3\) signs. Thus the weight difference between uniform words on orbits and the uniform class distribution is exponentially small, even after multiplying by the possible range \(k\). This transfers the statements to unmarked classes.

The \(\sqrt{\log k}\) gain over the constant-root shortfall comes from having \(k\) weakly correlated alignments. The proof does not assume independent alignments and does not claim a Gumbel correction.
