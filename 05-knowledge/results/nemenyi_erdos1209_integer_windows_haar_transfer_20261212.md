# Transferring the Fermat-shift clock to growing windows of ordinary integers

The [Haar-clock result](./lagrange_erdos1209_squarefree_fermat_shifts_haar_phases_20261212.md) gives a limiting squarefree frequency for random residue shifts in [Erdős #1209(iii d)](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d). There is a quantitative transfer to **ordinary positive integer shifts**, provided the window grows with the sampling range. This does not give one fixed integer shift that works infinitely often.

Let $n$ be uniform among $1\le n\le N$ with $n\equiv1\bmod4$. For any list of nonnegative offsets $b_1,\ldots,b_K\equiv0\bmod4$, let $P_N$ be the law of the vector $(1_{\mathrm{sf}}(n+b_i))_{i\le K}$. Let $P_{\rm H}$ be the corresponding joint law for independent uniform residues at every odd $p^2$ (one shared residue per prime for all offsets). For every fixed $\epsilon\in(0,1]$, uniformly for $\max b_i\le N^{2-\epsilon}$,
\[
 \operatorname{TV}(P_N,P_{\rm H})
 \ll_\epsilon \frac{K}{\log N}+K N^{-\epsilon/2}+N^{-1/2}.
\]
Thus $K=o(\log N)$ offsets can be tested jointly in this range without replacing the common prime residues by independent tests at each offset.

## Coupling and the two discarded tails

Truncate at odd primes $p\le Y=\gamma\log N$ for a sufficiently small absolute $\gamma>0$. The modulus $Q=\prod_{3\le p\le Y}p^2$ is at most $N^{1/2}$ by Chebyshev's bound for $\sum_{p\le Y}\log p$. Along the progression $1\bmod4$, any two residue counts modulo odd $Q$ differ by at most one. If the progression contains $L$ sample integers, the TV distance of its residue law from uniform is at most $Q/L$. The CRT then couples the two truncated prime vectors, and applying any of the $K$ tests cannot increase TV.

In the Haar model the probability that an omitted prime changes any bit is at most $K\sum_{p>Y}p^{-2}$. For a fixed offset in the integer sample, if $p^2$ divides the positive value tested then $p\le\sqrt{N+\max_i b_i}$. Each odd $p$ eliminates one residue class of the progression modulo $p^2$, and hence at most $L/p^2+1$ sample points. So the probability of any changed bit on the integer side is at most
\[
 K\left(\sum_{p>Y}p^{-2}+\frac{\sqrt{N+\max_i b_i}}L\right).
\]
Triangle inequality gives the claimed bound. The residue match is for the **whole** vector, so the common phase correlations are present in this transfer.

## Integer-window limit for the Fermat offsets

Take $b_k=2^{2^k}$ and $K_N=\lfloor\log_2\log_2 N\rfloor$ for $N$ large. Then $b_{K_N}\le N$, so the preceding TV bound tends to zero. Let $D$ be the random limiting frequency in the Haar proof. The proportion of squarefree translates in the window $\lceil K_N/2\rceil\le k\le K_N$ converges **in law over the integer shift $n\le N$** to $D$. Indeed, on the Haar side both initial-segment frequencies converge almost surely to $D$, so subtracting them shows convergence of the late-window frequency. TV transfers the finite-window law. The same proof gives convergence of its bounded moments.

There is also an exact limit for the fraction of integer shifts with **any** survivor in that late window:
\[
 \lim_{N\to\infty}\Pr_{n\le N,\,n\equiv1(4)}
 \big(\exists\,k\in[\lceil K_N/2\rceil,K_N]:n+2^{2^k}\text{ squarefree}\big)
 = \Pr_{\rm H}(D>0).
\]
On $D>0$ the Haar late windows eventually have survivors. On $D=0$ the Haar theorem says almost surely that a finite bank already covers all sufficiently late times, so the indicator eventually vanishes; the growing window avoids every finite initial exception. This explicitly handles the possible atom at zero, which weak convergence of frequencies alone would not do. The limit is at least $8/\pi^2$. Also at least a fraction $16/\pi^2-1-o(1)$ of the sampled integers have squarefree translates in at least half of that window: use convergence of the mean to $8/\pi^2$ and the inequality $\Pr(V\ge1/2)\ge2\mathbb E V-1$ for $0\le V\le1$.

None of these steps holds the shift $n$ fixed as $N$ grows. The large-square term used averaging over an interval of shifts. A diagonal choice of an integer from each window therefore cannot settle the fixed-shift conjecture.
