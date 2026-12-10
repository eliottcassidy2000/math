# Erdős #25: bounded distinct outside primes, with no graph hypothesis

**Restricted theorem.** Let the activated moduli be distinct, with arbitrary single residues. Suppose there is a fixed finite prime core \(S\) and a fixed integer \(k\) such that each rule uses at most \(k\) **distinct** prime factors outside \(S\). Then the union has natural density equal to its unactivated Haar mass. The exponents at all primes are arbitrary. There is no condition on how densely the outside primes co-occur and no bound on compatible gcds or on their multiplicities. In particular all moduli \(p^a q^b\), with arbitrary independently chosen residues, are admitted. This removes sparsity assumptions from the [prime-forest result](erdos25_bounded_treedepth_prime_support_erdos_20261210.md) in the bounded-support regime. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

The point is to remove repeated outside factors **at the current cutoff** by moving every small prime into the core. The remaining squarefree rule supports have uniformly many divisor tags, and short full-modulus truncation lets us use first-owner capacity in the moving charts with a fixed constant, even though their clocks are not unchanged.

**Literature correction and extension.** The fixed bounded-support case is already covered by [Plasma AI's October 2026 squarefull-kernel theorem](https://erdosproblems.ai/wiki/research/erdos_25/squarefull_kernel_truncation), which proves natural density for the more general condition of bounded exponent-one prime count. Sections 1–3 give an independent moving-chart proof of the stated special case. Section 4 below uses the same mechanism for a genuinely moving exceptional core; it does not claim priority for the fixed-rank result.

## 1. A finite first-owner estimate that does not use clocks

Take any finite family \(C_i\) of distinct residue cylinders with moduli \(q_i\le T\) in an integer interval of length \(T\), and suppose each \(q_i\) has at most \(K\) nontrivial divisors. Here distinct means distinct pairs (modulus, residue); first merge duplicates of that pair. Let \(\alpha\) be the fraction of interval integers in the union and let \(\beta\) be its Haar mass. Assign every covered integer to one of its cylinders and let \(c_i\) be its assigned fraction. Then \(\sum_i c_i=\alpha\le1\) and \(c_i\le 2/q_i\) by the usual progression count \(T/q_i+1\).

For every divisor tag \(d>1\) and residue \(s\bmod d\), set
\[
 b_{d,s}=\sum_{i:\,d\mid q_i,\ a_i\equiv s\bmod d}c_i .
\]
All these first owners are distinct integers in one class modulo \(d\); since \(d\le T\) for a nonempty tag, \(b_{d,s}\le2/d\). Put \(Z=\sum_i q_i c_i1_{C_i}\) on the profinite group. Its mean is \(\alpha\) and its diagonal variance is at most \(2\alpha\). A compatible distinct pair with gcd \(g>1\) contributes at most \(g c_i c_j\) to the covariance. Charge it to its **actual gcd** tag \((g,a_i\bmod g)\); no partition of primes is needed. Incompatible pairs have nonpositive covariance, and coprime pairs have zero. Hence the ordered off-diagonal total is at most
\[
 \sum_{d,s}d\,b_{d,s}^2
 \le2\sum_{d,s}b_{d,s}\le2K\alpha.
\]
By Cauchy–Schwarz on the union, \(\alpha^2\le\beta(\alpha^2+(2K+2)\alpha)\), and thus \(\alpha\le(2K+3)\beta\). This is a variant of the first-ownership method: no activation is used here, since ownership at the interval cutoff is paid by the uniform length bound \(q_i\le T\).

## 2. The moving squarefree window

Write \(L=\log X\), \(y=L^{1/3}\), and use the prime core \(S_X=S\cup\{p:p\le y\}\). For each rule write \(n=dq\) with full core part \(d\). By hypothesis every \(q\) has at most \(k\) distinct primes. Set \(W=(\log L)^{k+4}\), and cap the core exponent at
\[
 e_p=\begin{cases}\max(1,\lceil2\log W/\log p\rceil),&p\le W,\\1,&p>W.\end{cases}
 \qquad Q=\prod_{p\in S_X}p^{e_p}.
\]
The core reciprocal product is \(O_S(\log L)\), by the elementary Euler-product upper bound. Also \(\log Q\ll_S y\log y+W\log W+1\), using even the full integer sum in the first term. Here and below all estimates are as \(X\to\infty\) at fixed \(k,S\). Every fixed rule modulus eventually divides \(Q\): every one of its primes eventually joins the core, and its exponent cap tends to infinity. Define
\[
 R=\log Q+2\log L,\qquad N=Xe^{-2R}.
\]
We keep only \(d\mid Q\), squarefree \(q\), and \(n\le N\).

Discarding active rules violating these conditions costs \(o(1)\) in their summed reciprocal full moduli. The needed estimates are as follows.

1. **Large core coordinates.** The reciprocal sum of core parts not dividing \(Q\) is \(O_S(\log L/W)\), by bounding the union of violations by the Euler product times \(\sum_{p\in S_X}p^{-e_p-1}=O(1/W)\). The reciprocal sum of all outside parts \(q\le X\) supported on at most \(k\) primes is \(O_k((\log L)^k)\), by summing the prime-power reciprocal series for each chosen prime. Multiply the bounds, using distinct full moduli \(n=dq\).
2. **Repeated outside prime.** If \(q\) is not squarefree there is \(p>y\) with \(p^2\mid q\). Its own prime-power reciprocal sum is \(O(p^{-2})\); the other at most \(k-1\) factors contribute \(O_k((\log L)^{k-1})\). Sum over \(p>y\) and multiply by the core reciprocal product. The bound is \(O_{k,S}((\log L)^k/y)=o(1)\). If \(k=0\) this case is empty.
3. **Late full modulus.** For the remaining discarded rules \(q\in[Y,X]\) where \(Y=N/Q=Xe^{-2R}/Q\), and \(q\) is squarefree with at most \(k\) primes. The number of such outside integers \(\le u\) is \(O_k(u(\log\log u)^{k-1}/\log u+\sqrt u)\) for \(k\ge1\). To see this above \(\sqrt u\), take the largest prime factor (at least \(u^{1/(2k)}\)); sum the elementary prime-counting upper bound over quotients supported on at most \(k-1\) squarefree primes, with reciprocal sum \(O_k((\log\log u)^{k-1})\). Dyadic summation on \([Y,X]\) gives outside reciprocal mass \(O_k((1+R)(\log L)^{k-1}/L+(1+R)/\sqrt Y)\). Multiplying by the core reciprocal product still gives \(o(1)\), since \(R\ll_S L^{1/3}\log L+(\log L)^{k+4}\log\log L\). For \(k=0\), \(q=1\) is not late.

In each deletion, the normalized count of original activated hits is at most the reciprocal mass, because activation at \(n\) forbids the first canonical slot.

## 3. Apply the constant on every chart outside a fixed prefix

On a core chart \(x=b+Qt\) at cutoff \(X\), a kept rule is absent if \(b\not\equiv a_i\bmod d_i\); otherwise it has reduced modulus \(q_i\) and one residue modulo \(q_i\) by CRT because \(q_i\) is coprime to \(Q\). The available chart length \(T_b\ge X/Q-1\) exceeds \(N\) for large \(X\). Thus the reduced moduli \(q_i\le N\) fit Section 1, with \(K=2^k-1\), **even if we ignore activation entirely in that chart**. Each chart's Haar measure for these reduced moduli is the conditional Haar on \(x=b\bmod Q\), by the affine parameterization of the chart.

Write \(U\) for the full unactivated Haar union and \(U_J\) for a fixed finite prefix. Its lcm eventually divides \(Q\), so each chart is wholly inside or outside \(U_J\). Count all integers on the inside charts, costing \(\mu(U_J)+O(Q/X)\) after normalization. On every outside chart Section 1 uses the same constant; summing the relative bounds with weights \(T_b/X=1/Q+O(1/X)\) costs at most \((2^{k+1}+1)\mu(U\setminus U_J)+O_k(Q/X)\). The removed rules have \(o(1)\) normalized count by Section 2. Thus
\[
 \limsup_{X\to\infty}\alpha_X\le
 \mu(U_J)+(2^{k+1}+1)\mu(U\setminus U_J).
\]
Send \(J\to\infty\) and use finite-prefix periodicity for the lower bound. This proves the result. The same argument without the prefix gives the uniform cutoff \(\alpha_X\le (2^{k+1}+1)\mu(U)+o_{k,S}(1)\).

**Boundary.** A family containing all products of two distinct outside primes can have a complete co-occurrence graph, so this theorem is not a sparse-graph reformulation. Conversely the forest theorem may apply to families having a growing core whose removal does not leave a uniformly bounded number of outside prime factors under any *fixed* core. The constant here grows with \(k\); just taking \(k=k(X)\to\infty\) does not justify the fixed-prefix limiting step. A possible next lever is to weight or select the divisor tags used at the actual cutoff rather than charge every nontrivial divisor equally.


## 4. A moving exceptional core for first-power primes

For every sufficiently large \(X\), suppose there is a set \(E_X\) of exceptional primes, allowed to change arbitrarily with \(X\), satisfying
\[
 \sum_{p\in E_X}\log p
     =o\!\left(\frac{\log X}{(\log\log X)^k}\right),
\]
such that among the **active** moduli \(n_i\le X\), each has at most \(k\) primes outside \(E_X\) dividing it exactly once. There is **no bound** on how many primes divide any modulus twice or more. Then the same natural-density conclusion holds. In particular, the condition need not hold with any fixed exceptional prime set.

Use \(S_X=E_X\cup\{p\le y\}\), with \(y=L^{1/3}\) as above. Its reciprocal Euler product is \(O(\log L)\): it contains \(O(L)\) primes, the factors at \(p>L^2\) are \(1+O(1/L)\) in total product, and the rest are bounded by the Euler product up to \(L^2\). The coordinatewise valuation cap yields
\[
 \log Q \le \sum_{p\in E_X}\log p+O(y\log y+W\log W)=o(L/(\log L)^k).
\]
Any fixed prefix lcm eventually divides \(Q\), supplied by the small-prime part of the core regardless of \(E_X\).

For outside parts write \(q=t u\), where \(t\) is squarefree with at most \(k\) prime factors and \(u\) is powerful (every prime exponent at least two, including the case \(u=1\)). Drop coprimality to bound positive reciprocal sums. The total possible reciprocal sum of \(q\le X\) is \(O_k((\log L)^k)\), because the sum of reciprocals of all powerful integers converges. More precisely the reciprocal sum of possible powerful factors \(u>1\) supported on primes \(>y\) is
\[
 \prod_{p>y}\left(1+\frac{1}{p(p-1)}\right)-1
   \ll \sum_{p>y}p^{-2}\ll1/y.
\]
Thus the large-core deletion and all nonsquarefree outside deletions cost \(o(1)\), just as before (now with \(O((\log L)^{k+1}/y)\) for the latter). Late surviving squarefree parts use the same estimate from Section 2 with \(R=o(L/(\log L)^k)\), giving \(o(1)\) even after the core Euler product. No condition was needed on moduli \(n_i>X\).

One can use the sharper first-owner constant in these shortened charts. This is the totient-weighted version of the [bounded-rank estimate](https://erdosproblems.ai/wiki/research/erdos_25/bounded_prime_rank), with a small rounding term for an unactivated interval. Include the tag \(d=1\); for a compatible pair its full second-moment contribution is \(\gcd(q_i,q_j)c_ic_j\), and \(\gcd(q_i,q_j)=\sum_{d\mid \gcd(q_i,q_j)}\varphi(d)\). Summing all matching divisor-residue bins gives
\[
 \mathbb E Z^2\le\sum_{d,s}\varphi(d)b_{d,s}^2
 \le (1+N/T_b)\sum_i c_i\prod_{p\mid q_i}(2-1/p)
 \le (1+o(1))2^k\alpha .
\]
Here \(b_{d,s}\le1/d+1/T_b\), \(d\le N\), and \(N/T_b\to0\) uniformly across charts. The same prefix subtraction proves natural density, and also the uniform cutoff \(\alpha_X\le 2^k\mu(U)+o(1)\) for this moving class (the error depends on the stated rate of the core budget).

To see why the moving-core hypothesis is broader **even with divergent reciprocal sum**, let \(D_j\) be the product of the first \(j\) primes, and use the full moduli \(D_j q\) for all primes \(q\) in a finite interval \([A_j,B_j]\). Choose the intervals successively, each \(A_j>p_j\) so large that the new block is strictly beyond the old one and \(\log A_j\ge e^{j^2}\). Then choose finite \(B_j\) with \(\sum_{A_j\le q\le B_j}1/q\ge D_j\), possible by divergence of the prime reciprocal sum. Each block contributes at least one to the summed full reciprocals. The actual moduli are squarefree, so every fixed exceptional set leaves unbounded first-power rank. At cutoff \(X\) use as exceptional core the primes of \(D_j\) for the newest block with an active rule. All earlier \(D_i\) divide it, and at worst one terminal prime per modulus is outside. For \(k=1\) the log cost \(O(j\log j)\) is negligible against \(\log X/\log\log X\). Residues can still be chosen independently at all the moduli.


## 5. Cofactor-weighted moving conductors, including powers

The previous theorem admits a formulation that keeps the **actual** cofactor reciprocal budget rather than pricing every divisor of the moving period. Fix \(k\ge1\). At each \(X\), first allow omissions of total reciprocal modulus mass \(o(1)\) from the active rules. Suppose every remaining modulus has an assigned decomposition \(n=dq\), with \(d\mid Q_X\) and at most \(k\) primes dividing \(q\) exactly once. Put
\[
 H_X=\sum_{\text{distinct assigned }d}\frac1d.
\]
It is enough that \(\log Q_X=o(\log X)\) and
\[
 (1+\log Q_X)H_X(\log\log X)^{k-1}=o(\log X).
 \tag{*}
\]
In particular \(q\) need not be squarefree or coprime to \(Q_X\); the assigned \(d\) does not need to be the whole \(Q_X\)-part of \(n\). The resulting natural density is again \(\mu(U)\). For \(k=0\), \(\log Q_X=o(\log X)\) suffices by the same proof without a late squarefree part.

Here is how to promote the powerful parts without paying the larger reciprocal budget of the enlarged core. Write \(q=ut\), powerful part times squarefree exponent-one part as in Section 4. The standard powerful number count \(O(\sqrt z)\) follows by representing each powerful integer as \(a^2b^3\) with \(b\) squarefree and summing \(\sqrt{z/b^3}\). Consequently \(\sum_{u>M,\text{ powerful}}1/u=O(M^{-1/2})\), and the log of the lcm of the powerful integers \(\le M\) is \(O(\sqrt M\log(2M))\).

Set \(L=\log X\), \(M=(\log L)^{2k+6}\), and discard rules with \(u>M\). Summing first over the actual \(d\)'s pays at most \(O_k(H_X(\log L)^k/\sqrt M)=o(1)\). Here \(H_X\le\prod_{p\mid Q_X}(1-1/p)^{-1}=O(\log L)\) as before. Define the enlarged chart period by the **product**
\[
 P_X=Q_X\cdot\operatorname{lcm}\{u\le M:u\text{ powerful}\}
            \cdot\operatorname{lcm}\{1,\ldots,\lfloor\log L\rfloor\}.
\]
This ensures \(du\mid P_X\) even when factors overlap. The last factor contains every fixed original prefix period eventually, without requiring the assigned \(Q_X\)'s to exhaust it. The added cost in \(\log P_X\) is only a power of \(\log L\) times \(\log\log L\). Keep \(n\le X/(P_X^2 L^2)\). For any other retained-type rule, \(t\) lies above \(X/(P_X^2 L^2 Q_X M)=X^{1-o(1)}\). Sum its reciprocal weight using the short almost-prime bound, then sum \(1/u\) over powerful parts and \(1/d\) over the **original assigned cofactors**. This pays
\[
 O_k\left(H_X(\log L)^{k-1}
          \frac{1+\log P_X+\log Q_X+\log L+\log M}{L}\right)+o(1)
 =o(1)
\]
by (*) and the small added cost. We never multiply by the reciprocal product of all the new primes for this step.

On a chart modulo \(P_X\) the residual modulus is \(n/\gcd(n,P_X)\), a divisor of \(t\), and the exact congruence is obtained by dividing \(P_Xt'+b-a_i\equiv0\bmod n\) by \(\gcd(n,P_X)\) before inverting. The residual modulus is at most \(X/(P_X^2L^2)\), much shorter than the chart interval. Thus the squarefree \(2^k+o(1)\) first-owner bound and periodic prefix subtraction apply unchanged. This makes the weighted conductor argument work even with unbounded powerful outside support, without a new prime-power covariance lemma.
