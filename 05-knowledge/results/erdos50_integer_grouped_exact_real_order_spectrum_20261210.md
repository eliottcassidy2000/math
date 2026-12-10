# The real-order exact collision spectrum of finite-integer totient marks

December 10, 2026. The [finite-integer ultra-fine result](erdos50_integer_totient_collision_three_scales_20261210.md) gives the exact-radical collision constant at integer order. The [rank-two real-mark theorem](erdos50_rank_two_marks_finite_collision_core_20261210.md) confines genuine address coincidences to a finite prime core. Combining them gives all real orders at exact resolution, including the empirical Shannon entropy and the distribution of the size of the fiber seen by a uniform integer.

Let \(W(n)=\sum_{p\mid n}v_p\log(p/(p-1))\). Assume there is a finite prime set \(E\) such that equality of finite marked addresses forces equality of their prime membership outside \(E\); rational-rank at most two suffices. Partition the subsets of \(E\) into classes \(C\) with equal marked sums. Write
\[
 M_X(x)=\#\{1\le n\le X:W(n)=x\}.
\]
The constants below concern exact equality, not the rate of separation of nearby unequal real-valued centers.

## One random count gives the full spectrum

Put \(D_E=\zeta(2)^{-1}\prod_{p\in E}p/(p+1)\). Independently keep each prime \(p\notin E\) with probability \(1/(p+1)\), and write \(\Xi\) for this random allowed set. For a core class \(C\), let \(A_C(t)\) count the positive integers \(u\le t\) whose prime pattern on \(E\) is in \(C\) and all of whose other prime factors belong to \(\Xi\). Then, for every real \(q>0\),
\[
 \frac1X\sum_{x:M_X(x)>0}M_X(x)^q\to
 K_q(E)=D_E\sum_C \int_1^\infty \mathbb E[A_C(t)^q]\,\frac{dt}{t^2}.
\]
The same holds at \(q=0\) with the convention \(A^0=1_{A>0}\). In particular, with \(m_C=\min_{U\in C}\prod_{p\in U}p\),
\[
 K_0(E)=D_E\sum_C \frac1{m_C}.
\]
When no grouping occurs, \(E=\varnothing\) may be used and \(K_0=1/\zeta(2)\). For integer \(q=k\), expanding the integral over ordered tuples \(\boldsymbol u=(u_1,\ldots,u_k)\) gives
\[
 K_k(E)=D_E\sum_C
 \sum_{\substack{\boldsymbol u\ge1\\
                     \operatorname{supp}_E(u_i)\in C\ \forall i}}
 \frac{1}{\max_i u_i}\prod_{\substack{p\mid\prod u_i\\p\notin E}}\frac1{p+1}.
\]
This agrees with the old exact-radical constant when \(E=\varnothing\). The probabilities \(1/(p+1)\) here are squarefree-radical probabilities, not the \(1/p\) bits of the Bernoulli model.

## Proof and general observables

An exact center is uniquely labeled by its outside radical \(d\), squarefree and coprime to \(E\), and its class \(C\). Write every integer with that center uniquely as \(n=du\). The restrictions on \(u\) are \(\operatorname{supp}_E(u)\in C\) and \(\operatorname{supp}_{E^c}(u)\subseteq\operatorname{supp}(d)\). Define \(A_{d,C}\) using the deterministic outside set of \(d\), so the multiplicity is \(A_{d,C}(X/d)\).

More generally take \(f(0)=0\) on the nonnegative integers and suppose \(|f(j)-f(j-1)|\le C_f(j^k-(j-1)^k)\) for a positive integer \(k\). Expand \(f(A_{d,C}(X/d))\) as the telescoping sum over integer thresholds \(m\le X/d\). At a fixed threshold \(m\), the summand only depends on the divisibility of \(d\) at the finitely many primes \(\le m\) outside \(E\). Squarefree integers coprime to \(E\) have density \(D_E\) and, for each such finite set of primes, asymptotically independent divisibility probabilities \(1/(p+1)\). This follows by removing multiples of squares with Möbius inversion, imposing the finite local conditions first; the tails are bounded by \(\sum_{\ell>L}\ell^{-2}\). After division by \(X\), the fixed-\(m\) limit is therefore
\[
 \frac{D_E}{m}\,\mathbb E[f(A_C(m))-f(A_C(m-1))].
\]

To control the remaining thresholds \(m>U\), majorize by the corresponding telescoping increments for \(j^k\). Their sum counts ordered \(k\)-tuples with \(\max_i u_i>U\). If \(R_0=\operatorname{rad}_{E^c}(\prod_i u_i)\), each tuple has at most \(X/(R_0\max_i u_i)\) possible \(d\). The sum of these bounds after division by \(X\) is convergent: use \((\max u_i)^{-1}\le\prod_i u_i^{-1/k}\), then at each \(p\notin E\) the local factor is \(1+((1-p^{-1/k})^{-k}-1)/p=1+O_k(p^{-1-1/k})\), while the finitely many \(p\in E\) contribute finite geometric factors. The tuple tail tends uniformly to zero. Summing over all thresholds and integrating the corresponding step functions gives \(D_E\sum_C\int_1^\infty\mathbb E[f(A_C(t))]\,dt/t^2\). This proves the spectrum, including \(q=0\). For that last case the first admissible \(u\) is simply \(m_C\), independent of \(\Xi\).

## Entropy and a direct real-mark check

The same observable theorem with \(f(j)=j\log j\) gives the exact empirical Shannon entropy
\[
 H(W(U_X))=\log X-L_E+o(1),\qquad
 L_E=D_E\sum_C\int_1^\infty\mathbb E[A_C(t)\log A_C(t)]\,\frac{dt}{t^2},
\]
for \(U_X\) uniform on \(1,\ldots,X\). Here \(L_E=K'_1(E)\) by domination with a larger integer power. There is no assertion that this entropy is the Shannon dimension of the infinite Bernoulli model. For the fiber multiplicity of the observed integer, the limit probability of size \(j\ge1\) is \(jD_E\sum_C\int_1^\infty\Pr(A_C(t)=j)\,dt/t^2\), by the observable with \(f(m)=m1_{m=j}\); these probabilities sum to \(K_1=1\).

In the residue-two-mark example making \(\{2\}\) and \(\{7\}\) coincide, every \(d\le X/7\) coprime to 14 gives the two ordered pairs \((2d,7d)\) and \((7d,2d)\) of *different* radicals with the same exact reading. Thus \(K_2(E)\ge K_2(\varnothing)+6/49\), without knowing the rest of the core. On the other hand squarefree \(d\) in that range gives a disjoint forced merge of two ordinary radical centers, so \(K_0(E)\le 11/(12\zeta(2))\). Both controls compare actual integers rather than Bernoulli prefix weights.
