# Erdős 50: totient slopes, compact exceptional sets, and a smaller prime cutoff

**Status:** PROVED within the stated scopes; Erdős 50 remains OPEN. Research note, 2026-12-07. The statements below are partial results and reductions, not a solution of Erdős 50. No submission was made. [Pinned problem](https://conjectures.io/problems/erdos50-erdos-50) · [Lean source](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/50.lean).

## 1. Model and the question

Let \(a_p=-\log(1-1/p)\), and let \(B_p\) be independent Bernoulli variables with mean \(1/p\). The law \(\mu\) of \(Y=\sum_p a_pB_p\) is the limiting law of \(\log(n/\varphi(n))\). Indeed, CRT gives the finite-prime law and the average discarded log contribution is bounded uniformly by \(\sum_{p>y}a_p/p\ll(y\log y)^{-1}\). The latter estimate follows from the prime number theorem by partial summation. The map \(Y\mapsto e^{-Y}\) converts the result to the original totient ratio; on compact subintervals it is bi-Lipschitz with nonvanishing derivative. A finite positive derivative at an interior point \(t\) of the logarithmic distribution is equivalent to local rescaled measures \(\mu(t+h\,\cdot)/h\) converging vaguely to \(d\,dx\) for some \(0<d<\infty\).

The finite-address spikes and the singularity of the classical distribution are not claimed as new. See [Tenenbaum–Toulmonde on local asymptotics](https://projecteuclid.org/journals/functiones-et-approximatio-commentarii-mathematici/volume-35/issue-none/Sur-le-comportement-local-de-la-r%C3%A8partitionde-lindicatrice-dEuler/10.7169/facm/1229442631.pdf) and [Tenenbaum on additive distributions](https://tenenb.perso.math.cnrs.fr/PPP/note-distr-add.pdf).

## 2. Finite-prime transfer at any finite-slope candidate

Write \(Y=H_h+T_h\), with independent finite head \(H_h=\sum_{p\le y(h)}a_pB_p\) and nonnegative tail. Let \(\nu_h=\operatorname{Law}(H_h)\). Suppose \(y(h)\) is nonincreasing as a function of \(h\), and \(\mathbb E T_h=o(h)\).

**Proposition.** At any \(t\), finite local slope \(d\) of \(\mu\) is equivalent to the finite weighted counts \(\nu_h(t+h\,\cdot)/h\) converging vaguely to \(d\,dx\). More generally the two families of rescaled measures have the same subsequential tangent limits whenever \(\mu([t-r,t+r])=O(r)\) for all small \(r\), or whenever \(\nu_r([t-r,t+r])=O(r)\) for all small \(r\) (the bound may equivalently be assumed with some larger fixed multiple of \(r\)).

Here is the proof. Under the bound on \(\mu\), independence and \(\mathbb P(T_h\le h)=1-o(1)\) give
\[
\nu_h([t-u,t+u])\le
 \frac{\mu([t-u,t+u+h])}{\mathbb P(T_h\le h)}=O(u+h)
\]
uniformly for small \(u\). Under the bound on \(\nu_r\), first take \(u\ge h\). The common cutoff ordering gives \(H_h=H_{2u}+V\) with \(V\ge0\) independent and \(\mathbb EV\le\mathbb E T_{2u}=o(u)\). Hence
\[
\nu_h([t-u,t+u])\,\mathbb P(V\le u)\le
\nu_{2u}([t-2u,t+u])=O(u).
\]
For \(u<h\) use the bound at \(h\). Thus the head-in-window bound \(O(u+h)\) holds in either case.

For a compactly supported Lipschitz test function \(g\), compare \(g((H_h+T_h-t)/h)\) and \(g((H_h-t)/h)\). Conditional on \(T_h=v\le h\), the difference is at most \(\operatorname{Lip}(g)v/h\) and can be nonzero only in a head interval of mass \(O_g(h)\), for a contribution \(O_g(v)\). For \(h<v\le\rho\) with fixed sufficiently small \(\rho\), the union of the two possible head intervals is within distance \(v+O_g(h)\) of \(t\), giving the same bound. For \(v>\rho\), the constant bound on the difference is \(O_{g,\rho}(v)\). After averaging and dividing by \(h\), the error is \(O_g(\mathbb ET_h/h)=o(1)\). Local mass bounds and density of Lipschitz tests imply the assertion. Convergence to \(d\,dx\) gives the two one-sided difference quotients by testing intervals, since the limiting boundaries have zero mass. Conversely a finite derivative gives the full window limit and its needed local bound.

For example, with \(L=\log(1/h)\), take \(y(h)=\log L/(hL)\), up to integer rounding. The normalized comparison has error \(O_g(1/\log L)\) at a point of bounded local slope. This cutoff is smaller than the direct tail-probability cutoff \(L/(h\sqrt{\log L})\) by a factor of order \(L^2/(\log L)^{3/2}\). It does not make the finite counts uniform. Their exact weights are \(\prod_{p\le y}(1-1/p)/\prod_{p\in S}(p-1)\) at the log address \(\sum_{p\in S}a_p\), so the outstanding problem is to exclude a positive flat limit of these weighted counts, at *every* center. Mean-tail comparison is valid at a bounded-slope candidate, not as a global \(o(h)\) error in probability.

## 3. A compact full-dimensional set of infinite two-sided slope

**Theorem.** There is a compact Lebesgue-null \(K\subset(0,\infty)\) of Hausdorff dimension one such that at each \(t\in K\) both one-sided difference quotients of the CDF of \(\mu\) tend to \(+\infty\). Such sets can be placed inside any open interval in the positive support.

Take \(P_n\) powers of two with \(L_n=\log P_n\), and
\[
L_{n+1}=2L_n+\sqrt{L_n}+O(1)
\]
by upward rounding to a power of two. Start large. On \([P_n,2P_n)\), at every dyadic cell of length \(D\), discard its first and last \(\lfloor D/L_n^3\rfloor\) primes, discarding the whole cell if needed. At each level this costs \(O(P_n/L_n^3)\) primes, and there are \(O(L_n)\) levels. Thus the retained alphabet \(A_n\) has cardinality \(\asymp P_n/L_n\) by the PNT. Every surviving mark \(p_n\) has, including itself, at least \(\max(1,D/L_n^3)\) possible primes on either side in its cell. The replacement primes need not themselves be surviving marks.

Set \(K=\{\sum_n a_{p_n}:p_n\in A_n\}\). This is compact by uniform convergence. The suffix beyond level \(n\) is of size \(\asymp1/P_{n+1}\); different siblings at level \(n\) are separated by \(\gg P_n^{-2}\), as \(|a'(u)|=1/(u(u-1))\), and the suffix is \(o(P_n^{-2})\). The same separation for distinct level-\(n\) cylinders follows from the first differing digit. The number of prefixes is \(M_n=\prod_{j\le n}|A_j|\), with \(\log M_n=(2+o(1))L_n\) and \(M_n/P_{n+1}\to0\), the last because \(M_n\le 2^n P_n^2\) and \(P_{n+1}/P_n^2\gg e^{\sqrt{L_n}}\). This gives nullity. For the uniform branching law, a ball of radius \(P_{n+1}^{-1}\le r<P_n^{-1}\) intersects \(O(1+rP_n^2)\) level-\(n\) cylinders. Its mass is at most \(C(1+rP_n^2)/M_n\). Splitting at \(r=P_n^{-2}\) or testing the endpoints shows \(O_s(r^s)\) for all \(s<1\). The mass distribution principle gives dimension one.

For the density, put \(t_n=\sum_{j\le n}a_{p_j}\) and \(R_{n-1}=\prod_{j<n}(p_j-1)\). Work on the overlapping endpoints of the bands \(16/P_{n+1}\le r\le16/P_n\). One can choose at least a constant times
\[
\max(1,\min(P_n,rP_n^2)/L_n^3)
\]
primes \(p'_n\ge p_n\) with \(0\le a_{p_n}-a_{p'_n}\le r/8\): take the dyadic cell at an appropriate level containing the mark, or just the mark at the very smallest scale. Pin the finite prime address through \(y=P_{n+1}L_{n+1}^2\) to exactly the earlier prefix and the new \(p'_n\). Each such cylinder has probability \(\gg 1/(R_{n-1}P_nL_n)\) by Mertens. Independently the remaining tail is below \(1/(8P_{n+1})\) with probability \(1-o(1)\), by the mean bound and Markov. The total thereby lies in \([t-r,t]\), because \(t-t_n\) is between \(1/(2P_{n+1})\) and \(3/P_{n+1}\). These cylinders are disjoint.

For the right window, use the same replacement primes and additionally select one filler prime \(q\) with \(a_q\in[r/2,2r/3]\). There are \(\gg1/(rL_n)\) possible fillers, uniformly by PNT on intervals of fixed multiplicative ratio (\(\log(1/r)\asymp L_n\)). Exclude \(q=p'_n\) if necessary. These primes are above all earlier prefix primes, below \(y\), and the unordered final pair makes at most two copies of each cylinder. The cost per filler is a factor \(\asymp r\); the log weight places the total in \([t,t+r]\), with the same tail control. Thus the right-window bound loses at most one factor \(L_n\) versus the left. Both yield
\[
\frac{\mu([t-r,t])}{r},\ \frac{\mu([t,t+r])}{r}\gg
 \frac{P_n}{R_{n-1} L_n^5}\longrightarrow\infty
\]
uniformly on the band, since \(R_{n-1}\le 2^{n-1}P_{n-1}^2\) and \(P_n/P_{n-1}^2\gg e^{\sqrt{L_{n-1}}}\). Adding a finite prefix preserves the proof up to constant factors. Finite addresses are dense because \(a_p\downarrow0\) and \(\sum_pa_p=\infty\); choose such a prefix and start the later scales beyond its largest prime.

The same construction can enforce **any subpower lower rate** \(G(r)\to\infty\) for both slopes, uniformly on its compact set, if \(G\) is nondecreasing as \(r\downarrow0\) and \(\log G(r)=o(\log(1/r))\). Replace the correction in \(L_{n+1}\) by \(\sqrt{L_n}+2\log G(e^{-5L_n})\). Then \(L_{n+1}\le5L_{n-1}\) eventually; the bound \(P_n/(R_{n-1}L_n^5)\) exceeds \(G(r)\) on the entire \(n\)-th band. This is compatible with dimension one because the correction remains \(o(L_n)\).

## 4. Exact lower local-dimension spectrum

For \(0<\alpha<1\), set \(\lambda=1+1/\alpha>2\) and use \(L_{n+1}=\lambda L_n+O(1)\). The same separation yields a Cantor set of dimension \(\alpha\): now \(\log M_n=(\lambda/(\lambda-1)+o(1))L_n\). For the lower bound use the above Frostman calculation at the two end radii, now for \(s<\alpha\); the upper bound uses the \(M_n\) cylinders at radius \(O(1/P_{n+1})\). At those radii the address cylinder alone gives mass \(\gg1/(R_n L_{n+1})\). Thus \(\underline d_\mu(t)=\liminf_{r\downarrow0}\log\mu([t-r,t+r])/\log r\le\alpha\) throughout the Cantor set. The \(\alpha=1\) case follows from Section 3.

For any finite measure and \(q\ge0\), the set with \(\underline d_\mu\le q\) has Hausdorff dimension at most \(q\): for every \(s>q\) use arbitrarily small balls with mass at least \(r^s\), and the disjoint-ball covering lemma. Consequently each of these Cantor branching measures annihilates every stratum \(q<\alpha\), by its Frostman bounds at exponents between \(q\) and \(\alpha\). Almost every point for the branching measure belongs to the exact stratum \(\underline d_\mu=\alpha\). This proves that the exact lower-local-dimension stratum has Hausdorff dimension \(\alpha\) for \(0<\alpha\le1\). At \(\alpha=1\) the same branch-typical points have exact (not just lower) local dimension one since the slopes tend to infinity, yet can grow at any prescribed subpower rate. A dimension-one test cannot distinguish them from an actual finite-positive-derivative candidate.

## What is still missing

The compact sets prove a strong geometric result on exceptional points, not exhaustion of all points. A singular measure can have a finite positive derivative at some exceptional points. For #50 the required next step is to rule out a flat positive weighted-head tangent at every remaining center. Neither dense finite-address spikes, a full-dimensional blowup set, nor a power-law local-dimension spectrum settles that step.

## A single approximation is not enough, even with arbitrary supports

Let \(u_i=\sum_{p\in S_i}a_p\to t\) for any finite prime subsets, not necessarily nested. Put \(h_i=|u_i-t|\) and \(R_i=\prod_{p\in S_i}(p-1)\). A finite derivative at \(t\) requires \((R_i h_i\log(1/h_i))^{-1}\to0\). Otherwise on a positive-limsup subsequence one has \(h_i\max S_i=o(1)\). Freeze exactly \(S_i\) through \(y=(\epsilon h_i)^{-1}\log^2(1/(\epsilon h_i))\). Mertens and tiny remaining mean give mass \(\gg 1/(R_i\log(1/h_i))\) in \([u_i,u_i+\epsilon h_i]\); the constant may be taken uniform for each fixed \(\epsilon>0\) as \(i\to\infty\). A finite derivative \(d\) at \(t\) implies this mass divided by \(h_i\) tends to \(d\epsilon\) along either sign subsequence, contradicting the lower bound as \(\epsilon\downarrow0\). Exact finite addresses are excluded by the same cylinder estimate directly.

At every rational ratio \(x=A/B\in(0,1)\) that is not a finite Euler product, this necessary condition holds automatically. An approximant \(v=R/P\) has \(|v-x|\ge1/(BP)\), so \(R|v-x|\ge v/B\), and the log-coordinate distance is comparable near \(x\). For example \(x=3/4\) is not a finite Euler product: the largest selected prime always survives in the reduced denominator, so a denominator that is a power of two permits at most selection of the prime two. A universal proof by finding one heavy approximant at each center is therefore impossible within this criterion.

The smaller-cutoff theorem shows the required collective replacement: a positive tangent would give, for every fixed \(a<b\),
\[
\frac{1}{h\log(1/h)}
 \sum_{\substack{S\subset\{p\le y(h)\}\\ \sum_{p\in S}a_p\in[t+ah,t+bh]}}
 \frac{1}{\prod_{p\in S}(p-1)}
 \ \longrightarrow\ e^\gamma d(b-a).
\]
Here the Mertens normalization comes from \(\log y(h)\sim\log(1/h)\). This criterion applies in particular at the rational non-anchors where single cylinders cannot help.


[Other targets and the exact depth-seven certificate](OTHER-TARGETS.md).
