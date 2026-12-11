# Erdős #25: summing coherent quotient bands by first-cell mass

**Restricted logarithmic theorem.** Suppose the residues are coherent: one profinite center \(\alpha\) supplies the residue at every modulus in a set \(D\) of distinct moduli. Let \(e_q\) be the Haar mass of the cell first covered by \(q\) in increasing modulus order. Put
\[
 \ell(q)=1+\log(1+\log(2q)).
\]
If \(\sum_{q\in D} e_q\,\ell(q)\log(2+\ell(q))<\infty\), the activated union has logarithmic density \(\sum_q e_q\), uniformly in the coherent center. The hypothesis uses actual, disjoint Haar first-cell masses, not the generally much larger reciprocal rule masses. It gives a way to sum the previously uncontrolled unbounded, subpower quotient bands, subject to a tail condition. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25), including the general coherent case, remains open.

We use the author-recorded [coherent power-cutoff theorem and rough-number estimate](https://erdosproblems.ai/wiki/research/erdos_25/coherent_power_cutoff). Compare also [coherent annuli and shadows](https://erdosproblems.ai/wiki/research/erdos_25/coherent_annuli_and_shadows), which prices one relative-power annulus without asserting one may sum all the bands. Here the key changes are absolute quotient bands, an exponentially small shifted smooth-part error, and an explicit weighted sum over the selected first cells.

## 1. A uniform shifted smooth-part bound

Write \(I=[H,2H)\) for an integer window, take \(2\le K\le H\), and let \(y=K^\delta\), \(0<\delta\le1/40\), with \(y\ge e^4\). For every integer \(b\), outside a fraction
\[
 O\big(e^{-c/\delta}+K^{-1/5}+H^{-1/2}\big)
 \tag{1}
\]
of \(I\), the \(y\)-smooth part of \(|n-b|\) is at most \(K^{1/2}\); \(n=b\) is among the exceptions. Constants are absolute.

For \(p\le y\) let \(a_p\) be the least positive exponent with \(p^{a_p}>K^{1/4}\). Exclude every \(n\) for which any such \(p^{a_p}\mid n-b\). Their fraction is \(O(yK^{-1/4}+y/H)\), inside (1). Then the log smooth part is exactly
\[
 T(n)=\sum_{p\le y}\sum_{1\le a<a_p}(\log p)1_{p^a\mid n-b}.
\]
Let \(T_*\) denote this function on Haar, or bound it by the corresponding untruncated sum over independent geometric prime valuations. Its exponential moment at \(1/\log y\) is bounded by
\[
 \mathbb E\exp(T_*/\log y)
 \le\prod_{p\le y}\frac{1-1/p}{1-p^{-1+1/\log y}}\ll1 .
\]
Indeed the log of each factor is \(O((\log p)/(p\log y))\), uniformly when \(y\ge e^4\), and \(\sum_{p\le y}(\log p)/p\ll\log y\). Hence for an integer \(r\ge1\),
\(\mathbb E T_*^r\ll r!(\log y)^r\).

In the progression count for \(T(n)^r\), every product of divisibility indicators is one congruence modulo their lcm. Its probability differs from Haar by at most \(1/H\), even if that lcm exceeds \(H\). The sum of coefficients is at most \((y\log K/4)^r\), since each prime's truncated exponent is \(<(\log K)/(4\log p)\). Markov therefore gives
\[
 \frac{\#\{n\in I:T(n)>(\log K)/2\}}{H}
 \ll r!(2\delta)^r+\frac{(y/2)^r}{H}.
\]
Take \(r=\lfloor1/(8\delta)\rfloor\). The first term is \(O(e^{-c/\delta})\) by \(r!\le r^r\); the second is \(O(H^{-7/8})\) since \(K\le H\). This proves (1) without bounding the size of the shift \(b\).

## 2. Cover one absolute quotient band

Fix \(K\) and a window \(I=[H,2H)\). Consider hits with actual first modulus \(q=q(n)\) satisfying \(K\le H/q<K^2\). Use an integer \(b\) realizing \(\alpha\) on the finite set of moduli up to \(2H\). Outside (1), factor \(n-b=q s h\) with \(s\) the \(y\)-smooth part of \(|(n-b)/q|\) and \(h\) possibly negative and \(y\)-rough. Then \(s\le K^{1/2}\), so \(h\) ranges over an interval of length at least \(H/(q s)\ge K^{1/2}\ge y^5\). The translated rough-number upper sieve gives an upper count \(O(H/(qs\log y))\) for any fixed \(q,s\).

Now \(qs\) has first \(D\)-divisor exactly \(q\): a smaller generator dividing \(qs\) would also divide \(n-b\), hence already kill \(n\). All its prime factors are at most \(2H\), and the sum of \(1/(qs)\) over these smooth integers is bounded by \(Z_{2H}e_q\), where \(Z_{2H}=\prod_{p\le 2H}(1-1/p)^{-1}\ll\log(2H)\). This is the exact geometric Haar valuation law on the finite prime bank: an integer supported on the bank has probability \(1/(Z_{2H}m)\), and the first-cell condition at \(q\le 2H\) involves no primes outside the bank. Coherence makes that divisibility event have measure \(e_q\).

Combining gives the following bound on the normalized count in \(I\):
\[
 O\!\left(e^{-c/\delta}+K^{-1/5}+H^{-1/2}
    +\frac{\log(2H)}{\delta\log K}
         \sum_{\substack{q\text{ selected}\\K\le H/q<K^2}}e_q\right).
 \tag{2}
\]
Any further restrictions on the selected first moduli can be kept in the sum. This last point matters when the dyadic windows are aggregated.

## 3. Sum at logarithmic scale

The first-kill cells are unchanged after replacing \(D\) by its primitive core (discard any modulus divisible by a smaller generator). For fixed \(K_0\), hits with \(n/q(n)\le K_0\) have harmonic mass at most \(O_{K_0}(\sum_{q\le X,\,q\text{ primitive}}1/q)=o(\log X)\), uniformly in \(\alpha\). Primitive sets have logarithmic density zero by the [Davenport–Erdős multiples theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) and approximation from finite multiple generators. For fixed power delay \(q(n)\le n^{3/4}\) the cited coherent cutoff theorem gives natural density \(\beta=\sum e_q\), hence also logarithmic density \(\beta\), uniformly in \(\alpha\). It remains to bound the hits with \(q(n)>n^{3/4}\) and unbounded quotient.

Use dyadic windows \([H,2H)\) and quotient bands \(K_j=\exp(2^j)\le H/q<K_j^2\), \(j\ge J\). The remainder with \(H/q<K_J\) lies in bounded quotient \(n/q<2K_J\), already handled. Apply (2) with \(\delta_j=c_0/\log(j+2)\), where \(c_0>0\) is a sufficiently small absolute constant, and ignore the finitely many \(j\) where \(K_j^{\delta_j}<e^4\) by increasing \(J\). The first errors in (2) are \(O((j+2)^{-3}+K_j^{-1/5}+H^{-1/2})\). Summing \(j\ge J\) and then all dyadic windows up to \(X\), and dividing by \(\log X\), bounds the contribution from the first two by a tail tending to zero with \(J\). The \(H^{-1/2}\) errors are summable over the windows even after their number of possible bands \(O(1+\log\log(2H))\).

A window of normalized count \(\rho\) has harmonic mass at most \(\rho\). For the last term of (2), reverse the sums. Within the near-boundary layer \(q>n^{3/4}\), \(\log H\le(4/3)\log q\). For fixed \(q,j\), the number of dyadic windows with \(K_j\le H/q<K_j^2\) is \(O(\log K_j)\). This cancels the quotient-band width denominator in (2); moreover \(\log(2H)/\log X=O(1)\) for the windows used. Necessarily \(2^j=\log K_j\le O(\log q)\) in a contributing band. The normalized good contribution is thus bounded by
\[
 C\sum_{q\in D}e_q
     \sum_{\substack{j\ge J\\2^j\le C'\log(2q)}}\log(j+2).
\]
The inner sum is at most \(C''\ell(q)\log(2+\ell(q))\). For each fixed \(q\) it vanishes eventually as \(J\to\infty\). The assumed summability and dominated convergence kill this bound. Taking \(X\to\infty\) first at fixed \(J\), then \(J\to\infty\), rules out normalized harmonic excess in the entire near-boundary layer.

The remaining open issue is to remove the weighted first-cell condition, or to construct a coherent family with divergent weighted budget **and** genuine positive harmonic excess. Divergence or a large finite natural spike alone does not establish that.


## 4. Refinement: charge the actual cell compression

For each \(q\) with \(e_q>0\) write
\[
 h_q=\log\frac1{q e_q}\ge0 .
\]
One may weaken the theorem's moment condition to
\[
 \sum_{q:e_q>0} e_q\,\log(2+\ell(q))
      \bigl(1+\min\{\ell(q),h_q\}\bigr)<\infty .
 \tag{3}
\]
The quantity \(h_q\) measures how much of the original \(1/q\) cylinder survives previous moduli. In particular the logarithmic cost need not grow like \(\ell(q)\) for cells with modest compression.

Indeed the good-point argument in Section 2 can also bound each \(q\)'s smooth sum trivially by \(Z_y/q\ll(\log y)/q\), keeping its selected-cell estimate in parallel. Thus, before summing over \(q\) in that argument, take the smaller bound \(C\min(\log(2H)e_q/(\delta_j 2^j),1/q)\). After reversing the dyadic-window sum this prices each \(q,j\), divided by \(\log X\), by
\[
 O\!\left(\min\left\{\frac{\log(2q)}{\log X}\frac{e_q}{\delta_j},
                       \frac{2^j}{q\log X}\right\}\right).
\]
Set \(J_q=\lfloor\log_2(C'\log(2q))\rfloor\) with the cutoff constant from Section 3, and \(A_q=e_q\log(J_q+2)\). Since \(j\le J_q\), the last display is at most \(O((\log(2q)/\log X)\min(A_q,2^{j-J_q}/q))\). The log ratio is bounded on contributing cells. Summing over \(j\le J_q\) gives the cheaper of \(O(A_q(1+J_q))\) and
\[
 O\big(A_q(1+\log_+(1/(qA_q)))\big).
\]
For the second bound, sum the geometric tail on indices where \(2^{j-J_q}/q<A_q\); it costs \(O(A_q)\), and the remaining number of indices is \(O(1+\log_+(1/(qA_q)))\). These bounds give the summand in (3), up to absolute constants. For fixed \(q\) the contribution from \(j\ge J\) again vanishes eventually as \(J\to\infty\). The same dominated convergence argument therefore proves the refinement. This still requires a weighted tail condition; it does not assume that the total first-cell entropy is bounded for arbitrary systems.


## 5. The entropy moment is not automatic, even with small footprint

There is a single primitive, squarefree coherent modulus set \(D\) with arbitrarily small positive Haar union mass but
\[
 \sum_q e_q \log\frac1{q e_q}=\infty.
\]
This concerns **Haar first-cell compression**, not the relative entropy between activated integer counts and Haar cells. It does not give logarithmic excess. The prime-pool idea is related to the [public prime-block atom obstructions](https://erdosproblems.ai/wiki/research/erdos_25/prime_block_obstructions); here it is applied directly to the full first-cell masses.

Take target \(\lambda_j=2^j\). At stage \(j\), choose a finite pool of primes all larger than \(\lambda_j^{10}\) and all moduli of previous stages, with reciprocal sum \(\lambda_j+O(\lambda_j^{-10})\): stop adding primes when the target is first attained. Let \(r_j=\lceil \lambda_j+\sqrt{\lambda_j\log\lambda_j}\rceil\). Use all products of \(r_j\) distinct pool primes as this stage's generators. Different pools have disjoint support and occur in increasing modulus blocks; equal rank within a pool and disjointness between pools make the whole set primitive.

Under Haar the number of pool primes that divide the sample is a sum of independent Bernoulli variables. Its law differs from Poisson with the same mean by \(O(\lambda_j^{-10})\): couple each Bernoulli with a Poisson of its parameter, at error \(O(p^{-2})\), and sum over the pool. For \(\lambda=\lambda_j\) the probability of exactly \(r_j\) hits is \(\asymp 1/\lambda\) by Stirling, since the moderate-deviation exponent is \((r_j-\lambda)^2/(2\lambda)=\tfrac12\log\lambda+o(1)\). The probability of at least \(r_j\) hits is \(O(\lambda^{-1/3})\) by the Poisson Chernoff bound. Let \(\beta_j\) be that stage's footprint. The \(\beta_j\) are summable, and starting arbitrarily far out makes their sum arbitrarily small.

Split the ordered pool after its first half of reciprocal mass. With probability \(\gg1/\lambda_j\) there are exactly \(r_j\) hits and at least one lies in the second half: otherwise already the first half would contain \(r_j\) hits, an exponentially rare Chernoff event. On this event the stage's first divisor \(q\) is the unique product of the chosen \(r_j\) primes, with largest prime \(R\) in the second half. For any such first-divisor cell the exact stage-local mass is
\[
 e_q^{(j)}=\frac1q
        \prod_{\substack{p\text{ in pool}\\p<R,\ p\nmid q}}(1-1/p).
\]
This is because among the pool primes at most \(R\), precisely those in \(q\) must be present for it to be the product of the \(r_j\) smallest divisors from the pool. The excluded reciprocal mass in the first half is at least \(\lambda_j/2-o(1)\), since the \(r_j\) selected primes have total reciprocal at most \(r_j/\lambda_j^{10}\). Thus \(\log(1/(q e_q^{(j)}))\gg\lambda_j\) on cells of combined mass \(\gg1/\lambda_j\). Disjointness of the prime pools gives the exact global factor \(e_q=e_q^{(j)}\prod_{i<j}(1-\beta_i)\). It is bounded below relative to \(e_q^{(j)}\) and can only increase the compression logarithm. Therefore each stage contributes a positive absolute amount to the entropy sum, proving divergence.

In particular the weighted condition (3) cannot be inferred just from small Haar mass and primitivity. The example's zero-center union still has logarithmic density by Davenport–Erdős.


## 6. The entropy-divergent example is regular at every shift

In fact the example in Section 5 has **natural** density equal to Haar uniformly in its coherent center. This remains true with independent centers in different stages and arbitrary subsets of the stage generators (using the corresponding Haar union). Thus the entropy condition is not necessary even for uniform natural convergence. The extra structure here is the rank threshold within a pool.

At cutoff \(X\), a hit from stage \(j\) requires \(r=r_j\) specified distinct pool primes whose product is \(\le X\). Put \(\lambda=\lambda_j\), \(s=\sqrt{\lambda\log\lambda}\), \(L=\lfloor s/4\rfloor\), and \(y=X^{1/L}\), taking \(j\) large enough that \(L\ge4\). At most \(L\) primes in any such product can exceed \(y\). Hence at least \(R=r-L\) of the marked congruences at pool primes \(\le y\) hold at the hit. Let \(T_X(x)\) count how many hold and take \(h=\lfloor L/4\rfloor\). Exact CRT modulo each subset product gives
\[
 \frac1X\sum_{x\le X}\binom{T_X(x)}h
 \le \frac{(\lambda+O(\lambda^{-10}))^h}{h!}
       +\frac{y^h}{X}.
\]
The error is uniform over the specified prime residues: each subset has one congruence and there are at most \(y^h\) subsets. On a stage hit the left summand is at least \(\binom Rh\). Dividing gives a normalized stage count of at most
\[
 \frac{(\lambda+O(\lambda^{-10}))^h}{(R)_h}
       +X^{-3/4}
 \ll \lambda^{-c}+X^{-3/4}
\]
for an absolute \(c>0\), since \(R-h+1\ge\lambda+s/2\) for all large stages and \(h\asymp s\). This bound also covers any chosen subfamily. No independence between actual different stages is required. At most \(O(\log\log(3X))\) stages are active: already every stage-\(j\) modulus exceeds \((\lambda_j^{10})^{r_j}\). Summing the stage count over all sufficiently late \(j\), using geometric \(\lambda_j\), bounds the upper natural tail uniformly by a quantity tending to zero. Finite-prefix periodicity and the summable Haar footprints from Section 5 prove the uniform equality.

Thus a proof beyond the moment criterion can sometimes use rare **finite-rank occupancy** instead of controlling compression of individual first cells. The argument only bounds stages made from a designated pool and a sufficiently high required rank; no such structure is shown for arbitrary coherent sieves.
