# Gaussian information windows for the seven-symbol Pollock law

For the uniform vertical Pollock observable over every large eligible prime, the length-$L$ word distribution converges in **total variation** to the Frobenius model whenever $L\le (0.2398124\ldots-\epsilon)\log_2 p$. Conversely no distribution from at most $p$ samples can approximate that model when $L\ge(0.5212960\ldots+\epsilon)\log_2 p$: the distance tends to one. Both statements hold at either twist. The gap is not resolved. The absolute variation bound below uses arithmetic-group Plancherel; a distinct history-by-history certificate has its own explicit Gaussian mass window.

These are distribution statements, not lower bounds merely on the number of realized words and not results about integer representations in [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral). Start with the [growing-menu trace law](https://github.com/eliottcassidy2000/math/commit/bf4237f30d3e8adcb3745eed8ebcb196e682309d) and the seminar's [four-state word decoder and unequal cost language](https://github.com/eliottcassidy2000/math/commit/a71f7d72d9e1fa380de2be9e1f9a38b96f1a466d). Euler's boundary-bit observation is the link between the two information calculations below.

## Hidden probability and the cost of certifying it

Write $a$ for a solution of $243a^2=1$ in $\mathbb F_p$, $\chi(-3)=(-1)^e$ and use the shifts $2ai$ for a consecutive window. Let $q_{p,L}$ be the empirical word law with uniform input, omitting points where a shifted discriminant vanishes. The statistic at shift $h$ is $B(t-h)=2U(t-h)+\chi(1-243(t-h)^2)V(t-h)$, where $U,V$ are the numbers of roots minus one for the two cubics in the trace law. Use $L+3<p$ throughout the trace estimate; the stated obstruction for still longer words follows by projection to a logarithmic prefix.

In the ideal law, denote the two adjacent oddness inputs at site $i$ by $e+x_i$ and $e+x_{i-1}+x_{i+1}$, with $x_0,\ldots,x_{L+1}$ independent fair bits. The class of each even cubic is independently identity with probability $1/3$ and 3-cycle with probability $2/3$, conditional on the bits; each odd cubic is a transposition. Let $M$ be the number of even cubics among the $2L$, $J$ the number of identities, and $C=M-J$ the number of 3-cycles. Then a resolved history $h$ has ideal probability
$$
 P(h)=2^{-L-2}3^{-J}(2/3)^C.
$$
Up to a fixed factor independent of the word, its relative trace-error cost is
$$
 K(h)=2^L 3^J2^C.
$$
In detail, expand all the cubic class indicators: the dimension-weighted character norms are $1,4/3,1$ for identities, 3-cycles and transpositions. Pin the two boundary edge signs ($x_0,x_{L+1}$) using their quadratic character indicators, each of norm one. Other bits are already fixed by the first cubic signs. The growing-menu proof with [Deligne's weight bound](https://numdam.org/articles/10.1007/BF02684780/) still applies: the added two quadratic characters add only bounded ramification; their values are determined by the independent short-edge chain coordinates already in the affine sign law. Thus uniformly in $h$,
$$
 \left|q^{\rm hist}_{p,L}(h)-P(h)\right|
 \le A(L+1)p^{-1/2}(4/3)^C
 \le 4A(L+1)p^{-1/2}K(h)P(h).
$$
Here the fixed constant may absorb the $O(L)$ omitted inputs and normalization by their complement. Both distributions project to words by the same map, and a word has at most four resolved histories (one per initial two-bit state). A history's class pair is determined by each output and the state, since the two even/odd output sets at fixed first sign are disjoint and within each pair the labels distinguish the class choices.

## Two finite-range central limit laws

Put $b=\log_2(3/2)$. Conditional on the edges, $J$ is binomial $(M,1/3)$. The $2L$ bit-linear forms $x_i$ and $x_{i-1}+x_{i+1}$ are all distinct nonzero forms, hence pairwise independent over $\mathbb F_2$. Consequently $EM=L$, $\operatorname{Var}M=L/2$, $\operatorname{Var}(J-M/3)=2L/9$, and $\operatorname{Cov}(M,J-M/3)=0$. The exact additive statistics are
$$
 S_{\rm hist}=-\log_2P(h)=L+2+bM+J,\qquad
 R=\log_2K(h)=L+M+bJ.
$$
Thus define
$$
 H=1+b+1/3,\quad V=(b+1/3)^2/2+2/9,\qquad
 \mu=2+b/3,\quad W=(1+b/3)^2/2+2b^2/9.
$$
The centered fluctuations of $S_{\rm hist}$ and $R$ divided by $\sqrt L$ converge to centered normals of variances $V$ and $W$, respectively. Indeed the per-site vectors are stationary, bounded, and 2-dependent (the independent auxiliary draws choosing classes can be taken per site). A direct proof discards two sites between blocks of length $\lfloor L^{1/4}\rfloor$: the discarded centered sum is $o_{L^2}(\sqrt L)$ by finite dependence; the independent block sums have the same limiting variance and satisfy Lindeberg since a block is $o(\sqrt L)$. The same moment formulas apply to both twists. As a finite check, exact enumeration of the signs for $L=1,\ldots,12$ at both twists gives precisely the stated mean and variance of $M$.

Write $S=-\log_2 P_{\rm word}(w)$ for the projected ideal information. For the ideal random history, $\Pr(S_{\rm hist}-S\ge t)\le4\cdot2^{-t}$: conditional on its word, at most four histories can have posterior probability at most $2^{-t}$. In particular the difference is $o_P(\sqrt L)$ and the word information obeys the same Gaussian limit. This is stronger than merely losing at most two bits of mean entropy.

## The arithmetic TV bound and its certification window

Let $n=\log_2 p$. Keep the histories $\mathcal C$ satisfying $R\le n/2-3\log_2 n$. For $L=O(n)$ the sum of absolute errors on this set is $O(n^{-2})$, even though there are exponentially many histories: their individual errors are bounded by $O(n^{-2})P(h)$. For any two probability measures the total variation after restricting to a set with small summed error is at most the first measure's omitted mass plus that summed error. Apply this on histories and then project. For $L\le (1/(2\mu)-\epsilon)n$, the omitted ideal mass tends to zero by the variance bound. The bounded-length case follows directly from the uniform trace estimate. More precisely if $L=n/(2\mu)+s\sqrt n+O(1)$ for fixed real $s$, the certified mass tends to
$$
 \Phi\!\left(-s\sqrt{2\mu^3/W}\right),\qquad
 \limsup_{p\to\infty} d_{\rm TV}(q_{p,L},P_{\rm word})
 \le \Phi\!\left(s\sqrt{2\mu^3/W}\right).
$$
This uses $3\log_2 n=o(\sqrt n)$ and the normal law of $R$, and the coefficient is approximately $5.17415$. The mass limit is exact for this certificate, not a lower bound on the true TV distance.

## The support obstruction and its separate window

Every arithmetic law is supported on at most $p$ words. For any set $D$ of at most $p$ words and any $u>0$ its ideal mass is bounded by $\Pr(S\le n+u)+2^{-u}$, since every remaining word costs more than $n+u$ bits. Conversely the full ideal set with $S\le n-u$ has at most $p$ words. The best approximation by an arbitrary distribution supported on a fixed $D$ achieves TV equal to its omitted ideal mass (condition on $D$). Thus with $u\to\infty$ and $u=o(\sqrt n)$ the exact limiting best $p$-word TV error at $L=n/H+s\sqrt n+O(1)$ is
$$
 \Phi\!\left(s\sqrt{H^3/V}\right).
$$
The slope is approximately $3.31115$. The arithmetic TV error is at least that in the limit inferior, and tends to one for $L\ge (1/H+\epsilon)n$ (apply the variance bound on a log-length prefix when necessary). This second window is about finite support rather than trace error. Between the two constants, neither this certificate nor support alone decides whether extra arithmetic cancellation yields approximation.

## A stronger TV threshold from arithmetic-group Plancherel

The individual certificates are useful for specified words, but their Gaussian mass window is not the limiting approximation window. For total variation alone one can improve the lower threshold to $1/\log_2 18=0.2398124\ldots$.

Let $G$ be the arithmetic group of the $2L$ shifted cubics, and $G_0$ the geometric group. The growing-menu proof gives $|G_0|=3^{2L}2^{L+2}$: the even cubic coordinates give the full $A_3^{2L}$ and the signs have rank $L+2$. Since the full even subgroup is already geometric, $G/G_0$ is an elementary abelian 2-group, and since it is a finite-field constant Galois quotient it is cyclic. Hence $|G|\le8\cdot18^L$. Boundary signs are not needed in this argument, only the observed word.

Replace each arithmetic Frobenius conjugacy class by its uniform measure on elements of $G$, and let $\nu$ be the resulting central empirical probability. Let $\nu_0$ be uniform on the degree-one coset of $G_0$. Both project to the respective word laws. The difference of their densities with respect to uniform measure on $G$ is a class function $f$. For each irreducible character $\theta$ of $G$, the trace formula on the same tame open curve gives
$$
 |\langle f,\theta\rangle|\le A'(L+1)\dim(\theta)/\sqrt p,
$$
after subtracting the geometric-invariant main term, including the harmless normalization of omitted branch points. Parseval for the character basis of class functions and the regular character identity give
$$
 d_{\rm TV}(q_{p,L},P_{\rm word})
 \le \tfrac12\|f\|_2
 \le \tfrac12 A'(L+1)\sqrt{|G|/p}
 \ll (L+1)18^{L/2}/\sqrt p.
$$
So the Gaussian calculation for certified histories retains its exact content, but distributional approximation already holds across that first certificate window. Whether arithmetic cancellation closes the remaining interval up to the information-theoretic support threshold is still open.
