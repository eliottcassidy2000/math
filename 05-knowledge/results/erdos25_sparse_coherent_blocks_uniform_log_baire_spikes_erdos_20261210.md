# Erdős #25: uniform logarithmic density with generic full natural spikes

**Proved separation of the two density questions.** There is a single set of distinct moduli \(D\) whose multiples have Haar mass \(\beta>0\) as small as desired, with the following behavior under a common profinite shift \(z\). Activate \(n\equiv z\bmod q\) only at \(n\ge q\), for each \(q\in D\).

* Logarithmic density is \(\beta\) for **every** \(z\), uniformly in \(z\).
* For Haar-almost every \(z\), natural density is \(\beta\).
* For a comeager set of \(z\), lower natural density is \(\beta\) and upper natural density is \(1\). In fact the covered set contains consecutive windows of arbitrarily large multiplicative width.

There is also uniform logarithmic convergence if the shift is chosen **independently for each modulus block** and arbitrary subfamilies within the blocks are used. In that case the limiting Haar mass is that of the resulting translated union, not a common constant. This is not a logarithmic counterexample to [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

This construction combines the classical [Besicovitch/Davenport–Erdős distinction](https://www.renyi.hu/~p_erdos/1936-04.pdf) with two prior author-recorded mechanisms: [translation dynamics](https://erdosproblems.ai/wiki/research/erdos_25/translation_dynamics), which proves abstract uniform-versus-comeager dichotomies (and almost-everywhere natural convergence), and the [uniform long-window bound for a single common-shift block](https://erdosproblems.ai/wiki/research/erdos_25/independent/harmonic_bounds_and_common_shifts), stated there for ratio two. What is explicit here is one board attaining the opposite natural and logarithmic branches simultaneously, with uniformity even across different block shifts and subfamilies.

## 1. A long-window bound for each fixed block ratio

For any fixed integer \(C>1\) and \(\varepsilon>0\), there are \(G\ge2\) and \(Q_0\) such that for \(Q\ge Q_0\), any integer translate \(a\), any integer interval \(I\) of length \(H\ge GQ\), and any subset \(D'\subset[Q,CQ)\),
\[
 \#\{x\in I:\exists q\in D',\ q\mid x-a\}\le\varepsilon H .
 \tag{1}
\]
Here and below all moduli are positive integers. It suffices to take the whole block. For completeness the fixed-ratio generalization of the long-window proof is short. Fix a squarefree modulus \(P\). In a residue \(r\bmod P\) the normalized upper count obtained by summing the individual congruences is at most
\[
 P^{-1}\sum_{Q\le q<CQ}\frac{(q,P)}q\,1_{(q,P)\mid r-a}+O(CQ/H).
\]
For fixed \(P,C\), the sum converges uniformly in \(r,a\), as \(Q\to\infty\), to \((\log C)W_P(r-a)\), where
\[
 W_P(t)=\prod_{p\mid P,\ p\mid t}(2-1/p)
           \prod_{p\mid P,\ p\nmid t}(1-1/p).
\]
Indeed, group the harmonic sum by \(\gcd(q,P)=d\), which has density \(\varphi(P/d)/P\), and factor the result. For uniform \(t\bmod P\) the divisibility tests are independent. With \(P\) a product of successively more initial primes,
\[
 \mathbb E\log W_P=-(1-\log2)\sum_{p\mid P}p^{-1}+O(1),
 \qquad \operatorname{Var}(\log W_P)\ll\sum_{p\mid P}p^{-1}.
\]
Thus \(W_P\to0\) in probability by Chebyshev and divergence of prime reciprocals. Count the residues with \(W_P>\eta\) trivially (each has normalized count \(\le1/P+1/H\)); on the others use the summed incidence bound. Choose \(\eta\) so \(\eta\log C\) is small, then \(P\) with small exceptional residue mass, then \(Q_0,G\) to suppress the two finite errors. This proves (1). Each finite block with a profinite shift has one common integer representative modulo its lcm, so (1) applies unchanged; its unactivated Haar mass is \(\le\varepsilon\) by letting \(H\to\infty\).

## 2. Choose the block schedule before choosing any shifts

Choose \(C_j\to\infty\) through integers and positive summable \(\varepsilon_j\), with sum smaller than the desired upper bound for \(\beta\). The ratios \(C_j\) may grow as fast as desired. Apply (1) to each pair and fix \(G_j,Q_{0,j}\). Choose \(Q_j\) increasing recursively, with \(Q_j\ge Q_{0,j}\) and with the blocks \([Q_j,C_jQ_j)\) disjoint. Also require
\[
 \log Q_j\ge j^2\sum_{i\le j}(3+\log G_i).
 \tag{2}
\]
Finally choose \(Q_{j+1}\) so large relative to the lcm and largest modulus of all first \(j\) blocks that their maximum normalized counting discrepancy at \(Q_{j+1}-1\), including finite activation corrections, is \(o(1)\) as \(j\to\infty\). This is possible because each block is finite when the next one is chosen. Take \(D\) to be the full collection of block moduli. Each block has Haar mass at most \(\varepsilon_j\), so \(\beta\le\sum_j\varepsilon_j\), and \(\beta>0\) because \(D\) is nonempty.

Consider even independent block shifts and subfamilies. For a fixed block \(i\), its activated harmonic mass up to \(X\) is zero unless \(Q_i\le X\). Before \(A_i=\lceil G_iQ_i\rceil\) its mass is always at most \(3+\log G_i\), just by summing over the whole integer interval from \(Q_i\). Afterwards each dyadic interval \([2^t A_i,2^{t+1}A_i)\) has length at least \(G_iQ_i\), so the harmonic count contributes at most \(\varepsilon_i\) by (1); bound the last partial interval by its full interval. Thus the total tail mass from blocks \(i\ge J\), divided by \(\log X\), is at most
\[
 \frac{\sum_{i\le j}(3+\log G_i)}{\log X}
   +O\!\left(\sum_{i\ge J}\varepsilon_i\right),
 \qquad j=\max\{i:Q_i\le X\}.
\]
The first term is \(O(j^{-2})\) by (2). All constants here are uniform in the shifts and subfamilies. For fixed \(J\) the finite-prefix density converges uniformly: there are only finitely many choices of subfamilies and residue patterns modulo that fixed period. The Haar measure of the unretained union adds at most \(\sum_{i\ge J}\varepsilon_i\). Let \(X\to\infty\) and then \(J\to\infty\); this proves the claimed uniform logarithmic conclusion.

## 3. Natural spikes under one common shift

Now take all of \(D\) and one common \(z\). Finite prefixes give lower natural density at least \(\beta\) for every \(z\). At \(Q_{j+1}-1\) only the first \(j\) blocks could be active, so the counting gap in the construction gives lower natural density exactly \(\beta\) for every \(z\). Almost-everywhere equality of upper natural density follows from the ergodic theorem for addition by one on \(\widehat{\mathbb Z}\) applied to the unactivated union indicator; this rotation is ergodic since one generates a dense subgroup. The activated set lies inside that full trace and contains every finite prefix eventually.

For the category assertion, fix any basic chart \(z\equiv r\bmod M\), \(r\ge0\). For arbitrarily late \(j\) prescribe \(z\equiv r\) modulo the lcm of \(M\) and all moduli from block \(j\); this gives a nonempty narrower chart. There, **every** \(x\in[Q_j+r,C_jQ_j+r)\) is activated: take the legal distinct modulus \(q=x-r\) in block \(j\). At cutoff \(C_jQ_j+r-1\) the covered fraction is at least \((C_j-1)Q_j/(C_jQ_j+r-1)\), tending to one. The property that block \(j\) supplies such a full shifted window with \(0\le r\le Q_j\) is open, since it is a finite union of congruence conditions. For each \(j_0\), the union of these properties over \(j\ge j_0\) is dense by the chart argument. Baire's theorem gives the asserted comeager set. The multiplicative widths of the full covered windows tend to infinity there as well.

Thus neither Haar-almost-everywhere natural convergence nor topologically generic failure of natural convergence determines the logarithmic behavior. Even full natural spikes over log windows of unbounded absolute length can disappear in the normalized logarithmic density. A counterexample to #25 must retain a positive **normalized harmonic** excess, not merely large ordinary counting excursions.
