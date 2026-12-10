# Five distinct and balanced tetrahedral values for all but O(X^(5/6+epsilon)) targets

December 10, 2026. The [modular short-box argument](https://github.com/eliottcassidy2000/math/commit/eac49df73e3599dbdd5ba266804c7e376aa07429) used $F(t)=36t^3-t=T_{6t-1}$ to get a uniform positive local density. Here the *same* restriction gives actual equalities over the integers, using a real singular integral and spending a square-mean bound on the major-arc approximation error as well as on the minor arcs.

**Sharp-cutoff theorem (improved to $5/6+\\epsilon$ below).** For every fixed $\eta>0,\epsilon>0$, all but $O_{\eta,\epsilon}(X^{13/15+\epsilon})$ integers $N\in[X,2X]$ are sums of five distinct positive tetrahedral numbers, all five indices $5\bmod6$, and each individual tetrahedral value lying in $[(1-\eta)N/5,(1+\eta)N/5]$. This leaves an exceptional set and does not prove [Pollock's conjecture](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral).

## A fixed real box

Take $0<u<v$ fixed and $I_H=(uH,vH]$. Write $S(\alpha)=\sum_{x\in I_H\cap\mathbb Z}e(\alpha F(x))$, $V(\beta)=\int_{I_H}e(\beta F(t))\,dt$, and denote the representation count at $N$ by $R(N)$. For $N/H^3$ in a fixed compact subinterval of $(180u^3,180v^3)$ we will show that $R(N)\gg H^2$ except for $O_\epsilon(H^{13/5+\epsilon})$ integers.

The singular series $\mathfrak S(N)=\sum_{q\ge1}\sum_{(a,q)=1} e(-aN/q)(C_q(a)/q)^5$ is absolutely convergent with a uniform positive lower bound, as in the modular result. Indeed $|C_q(a)|\le 2^{\omega(q)}\sqrt q$ for primitive $a$, and the complete densities at every modulus have a uniform positive lower bound, by nonsingular lifting and the permutation property at 2 and 3. Passing along moduli divisible by all $q$ up to a growing cutoff identifies that lower bound with the infinite series by absolute convergence.

On the positive box, $F'(t)\asymp H^2$, so change variables and integrate by parts to get $V(\beta)\ll H(1+H^3|\beta|)^{-1}$. Consequently $J_H(N)=\int_{\mathbb R} V(\beta)^5e(-N\beta)\,d\beta$ is absolutely convergent and, by Fourier inversion, the convolution density for five real values $F(t)$ with $t\in I_H$. It is $\gg H^2$ in the stated compact interval: fix the first four variables in a small box of volume $\gg H^4$ around the common inverse point for $N/5$; the fifth can then be solved inside $I_H$, with derivative $\asymp H^2$.

## Price both types of arc error in square mean

Put $Q=H^{4/5}$. Use the disjoint major arcs around reduced $a/q$, $q\le Q$, given by $|\alpha-a/q|\le 2Q/(qH^3)$, with coordinates modulo one. On the complement, Dirichlet approximation at height $\lfloor H^3/Q\rfloor$ gives denominator $Q<q\le H^3/Q$, and [Weyl's cubic inequality](https://www.math.purdue.edu/~twooley/publ/1995%20tws.pdf) yields $|S(\alpha)|\ll_\epsilon H^{1+\epsilon}Q^{-1/4}$. (The factor 36 in the leading coefficient changes the reduced denominator by at most 36.) The eighth moment for a fixed integer cubic is $\int_0^1|S(\alpha)|^8\,d\alpha\ll_\epsilon H^{5+\epsilon}$ by Hua's lemma, in its polynomial form, e.g. [Lemma 4.2 here](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/jlms.70044). The moment for the positive subinterval is at most the moment for the larger symmetric interval by orthogonality and monotonicity of the count. Thus the square-integral of $S^5$ on the minor arcs is $\ll_\epsilon H^{7+\epsilon}Q^{-1/2}$.

On a major arc, with $z=H^3(\alpha-a/q)$, the usual summation by parts in residue classes gives $S=M+E$ where $M=C_q(a)V(\alpha-a/q)/q$ and $|E|\ll q(1+|z|)\ll Q$. In particular $|M|\ll_\epsilon H q^{-1/2+\epsilon}(1+|z|)^{-1}$. Set $M=0$ on minor arcs. On major arcs,
$$
 |S^5-M^5|^2\ll Q^2|M|^8+Q^{10}.
$$
The integral of $|M|^8$ is $O(H^5)$, by the convergent denominator sum $\sum_q2^{8\omega(q)}q^{-3}$ after including the at most $q$ numerators and integrating $(1+|z|)^{-8}$ against $H^{-3}\,dz$. The total measure of major arcs is $O(Q^2/H^3)$. Thus
$$
 \int_0^1 |S^5-M^5|^2\ll_\epsilon
 H^{7+\epsilon}Q^{-1/2}+H^5Q^2+Q^{12}H^{-3}
 \ll_\epsilon H^{33/5+\epsilon}.
$$

The $N$-th Fourier coefficient of $M^5$ is $\mathfrak S(N)J_H(N)+O_\epsilon(H^2Q^{-1/2+\epsilon})$: the omitted denominator tail is $O_\epsilon(Q^{-1/2+\epsilon})$, and for $q\le Q$ the omitted integral tail costs at most $O(H^2(q/Q)^4)$ before multiplying by the absolute bound $O_\epsilon(q^{-3/2+\epsilon})$ for that denominator's coefficient. These are uniform errors. By Bessel, the number of coefficients of $S^5-M^5$ of magnitude at least a fixed positive multiple of $H^2$ is $O_\epsilon(H^{13/5+\epsilon})$. This proves the fixed-box assertion.

## Balance and distinctness

Cover $[X,2X]$ by $O_\eta(1)$ subintervals on each of which a fixed real parameter box of width a small fixed multiple of $X^{1/3}$ surrounds the common inverse point for $N/5$. Choose the subintervals shorter by a fixed factor than the resulting five-value range. Then all five selected values lie in $[(1-\eta)N/5,(1+\eta)N/5]$, and their target range sits in a compact interior interval for the box throughout. Take $H\asymp X^{1/3}$ and sum the exceptional bounds. Within a fixed box there are only $O(H^4)$ tuples with a repeat, summed over all $N$. They cannot exhaust a lower count $\gg H^2$ on more than $O(H^2)$ targets. Discarding those targets ensures the five values can be distinct as asserted.

## Stronger exponent by smoothing the same physical boxes

The theorem actually holds with **$5/6+\epsilon$** in place of $13/15+\epsilon$. Replace the indicator of $I_H$ by a fixed nonnegative smooth function $w(t/H)$ supported in that box, with $0\le w\le1$ and strictly positive on an interior subinterval. Choose the compact target interval inside the corresponding fivefold real range. All the singular-series statements are unchanged and the weighted singular integral keeps its $\gg H^2$ lower bound, by making the common inverse point lie in the subinterval where $w>0$. In the dyadic-cell argument the target windows can be chosen accordingly. Hua's eighth moment still holds for the weighted sum: expansion by orthogonality gives a nonnegative weighted count bounded by the unweighted count.

Let $Q=H^{1-\nu}$ with arbitrary fixed $0<\nu<1/10$ and take the same arc rule. Poisson summation in each congruence class gives the same main term $M=C_q(a)V_w(\beta)/q$ on the arc $a/q+\beta$, where $V_w(\beta)=\int w(t/H)e(\beta F(t))\,dt$. In the term of Poisson frequency $k\ne0$, the phase in the scaled variable $s=t/H$ is
$
 \beta F(Hs)-Hks/q.
$
Its derivative differs from $-Hk/q$ by $O(Q/q)$, and its higher derivatives on the support of $w$ are $O(Q/q)$. As $Q/H\to0$, it is nonstationary uniformly. Repeated integration by parts gives the unscaled integral $O_A(H(q/(H|k|))^A)$ for any fixed $A$. The complete twisted sum prefactor after division by $q$ has absolute value at most one. Summation over nonzero $k$ gives $S_w-M=O_A(H(q/H)^A)$, uniformly on the major arcs, and hence $O(H^{-100})$ with $A$ sufficiently large in terms of $\nu$. The uniform Fourier main-term truncation still costs only $O_\epsilon(H^2Q^{-1/2+\epsilon})$, precisely as above.

On the minor arcs, partial summation transfers the Weyl bound to $S_w$ (the smooth weight has bounded total variation). Thus the square-integral of the minor fifth powers is $\ll_\epsilon H^{7+\epsilon}Q^{-1/2}=H^{13/2+\nu/2+\epsilon}$, and the major approximation loses only a negligible amount in square mean. Bessel now gives at most $O_\epsilon(H^{5/2+\nu/2+\epsilon})$ exceptions. Letting $\nu$ be small in terms of the desired exponent error proves the stated $5/6+\epsilon$ on the $X$ scale. Tuples with a repeated index still affect at most $O(H^2)$ additional targets. The smooth proof, unlike the preliminary sharp-cutoff bound, spends no power on major-arc approximation.

## Archive transfers

- [The finite-section ribbon Fourier audit](https://github.com/eliottcassidy2000/math/commit/bc886e11fdc64e8446bb80c7f27cf21cb14692b4) suggested separating large-frequency effects from the approximation error on small denominators. Here both errors get a square-mean budget.
- [Tournament spectral participation](https://github.com/eliottcassidy2000/math/commit/29352803fd6148320fa97830c41fbb5348e68d76) supplied the distinction between a spectral energy bound and a uniform claim about each target. Bessel discards precisely the anomalously large coefficients.
- [The Platonic fivefold analogy](https://github.com/eliottcassidy2000/math/commit/5032ad3f6602f07db86024745503cbf21dbb0eb3) suggested retaining a genuinely balanced five-variable box and making its real positivity a separate proof, rather than letting an abstract fivefold count stand in for geometry.
- The totient seminar's exact versus near laws suggested insisting on actual equalities here. The new cubic cancellation constructions show how to produce special identities, but are neither used nor needed for the density bound.
