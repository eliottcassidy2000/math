# Random thinning removes the deletion-entropy loss in the near-quarter row sieve

[The conditional prime-pool sieve](https://github.com/eliottcassidy2000/math/commit/4e6681c686cbed36ccdbe3467cabcf6df9c5d459) gives a stretched-log exceptional bound for a restricted first denominator. Its [distinct-row version](https://github.com/eliottcassidy2000/math/commit/7b19d849b14d3156583ae420a4d5758e21ae6c94) deletes all possible small sets of rows by a union bound, paying extra logarithmic factors. Use [Fermat's independently developed output-thinning operation for the quartic-log bank](https://github.com/eliottcassidy2000/math/commit/2159a3f20b264c60d2654ed1021341c6d4f768e0), now with the conditional stretched-log transfer: use one independent coin per **row**, not per factor tuple. This gets the full saving scale as the number of guaranteed distinct rows.

**Theorem.** Fix \(A>0\), \(0<a\le A,\ a<1\), and \(w>1\). Let
\[
0<\eta<\min\!\left\{\frac{a\log w}{\log(1+w)},\frac{(1-a)\log w}{w}\right\},
\qquad W=(\log X)^\eta .
\]
Apart from \(O_{A,a,w,\eta}(X e^{-W})\) exceptions, every prime \(p\equiv1\bmod4\) in \([X,2X]\) has at least \(\lfloor W\rfloor\) **distinct** smallest denominators in Erdős–Straus representations with \(0<4x-p\le(\log X)^A\). The certificates can be taken from the [single product target \(-1\) bank with no small-divisor conditioning](https://github.com/eliottcassidy2000/abstract-structures/commit/62ce929919778c83aeb3fa121dc02775852cf81a). The theorem is not a claim about every prime or about the unrestricted exceptional set.

## Why averaging over a thinning costs no simultaneous CRT levels

Use the parameters of the single-target bank. For each admissible row \(m\), let \(u_m\) be its expected tuple-witness mass in the independent CRT model; put \(\mu=\sum_m u_m\). Choose \(c>\eta/\log w\) with the strict overlap and transfer inequalities from the source. Then \(\mu/W\to\infty\), and \(\max_m u_m=o(1)\): the latter follows from the upper last-pool residue mass and \(c\log(1+w)<a\), using \(\phi(m)=m^{1-o(1)}\) uniformly on the specified row interval. Suppress each row with probability \(1/2\), independently, and write \(\mu'\) for the retained mass. With \(u_m\le1\) for large \(X\),
\[
\Pr(\mu'<\mu/4)\le
e^{\mu/4}\prod_m(1+e^{-u_m})/2
\le e^{-\kappa\mu},
\qquad \kappa=(1-e^{-1})/2-1/4>0.
\]
Indeed \(1-e^{-u}\ge(1-e^{-1})u\) on \([0,1]\).

For **each fixed good thinning**, the original argument gives \(O(Xe^{-4W})+X^{o(1)}\) integer exceptions. Apply its final last-pool trimming at mass \(4W\) instead of \(W\). The model's intersection sum and maximum neighbor mass only decrease in absolute terms: originally the sum is \(o(\mu)\), hence \(o(\mu')\) on good thinnings. Suen's bound still gives independent no-event probability \(\exp(-\Omega(\mu'))=o(e^{-40W})\). Active-label overflow, CRT truncation degrees, and floor-error budgets in the source are unchanged up to constants. Specifically the first-pool estimate is uniform on every subset of the original labels, the second Bonferroni degree remains \(O(W)\), and the two strict inequalities on powers of \(\log X\) continue to give \(X^{o(1)}\), uniformly over thinnings. There is **no summation of CRT moduli across different thinnings**: take the expectation of this uniform integer bound. On the exponentially rare bad thinnings use the trivial count \(O(X)\). Thus the average number of primes with no remaining certified row is \(O(Xe^{-4W})+X^{o(1)}\).

For any particular prime \(p\), let \(R(p)\) be the number of distinctly certified rows in the original bank. The probability over thinning that it has no certified row is exactly \(2^{-R(p)}\), regardless of how many factor tuples certify any row. Therefore
\[
\sum_{\substack{X\le p\le2X\\p\equiv1\ (4)}}2^{-R(p)}
\ll Xe^{-4W}+X^{o(1)}.
\]
Primes with \(R(p)<W\) each contribute at least \(2^{-W}\), which proves the asserted bound (with room in the exponential constant). This argument upgrades existence to a fractional-exponential moment of **physical rows** without a deletion-set entropy term.

## Optimizing the stated pool budget; mixing widths cannot improve that budget

For the coefficient model in the single-target proof, a pool of log–log width \(w>1\) earns \(\log w\) in the witness exponent, pays \(\log(1+w)\) in the overlap constraint, and pays \(w\) in the CRT width constraint. For any mixture of widths, write \(u=w/\log(1+w)\) and \(v=\log w/\log(1+w)\). The function \(v\) of \(u\) is strictly concave. In fact put \(\lambda=\log(1+w)\), \(h=\log w\); \(u\) is increasing, and the sign of the derivative of the slope \(dv/du\) is the sign of
\[
\lambda\left(\frac{h+1/w}{(1+w)^2}-\frac{\lambda}{w^2}\right)<0.
\]
To see negativity, \(h<\lambda\) and \(w<(1+2w)\lambda\) for \(w>1\). Jensen with weights proportional to each pool's \(\log(1+w)\) says that a common width at the same total CRT-width-to-overlap ratio gives at least as much witness exponent. This is a statement about the **two budget inequalities used in that proof**, not an upper bound on what other pool arguments might do.

For common width the optimal \(a\) is the lesser of \(A\) and \(\log(1+w)/(w+\log(1+w))\). The unconstrained optimal width is the unique \(w_*>1\) solving
\[
w+\log(1+w)=w\log w\bigl(1+1/(1+w)\bigr);
\]
the difference has derivative \(-\log w(1+1/(1+w)^2)<0\). Numerically \(w_*=3.221740768\ldots\), \(A_*=\log(1+w_*)/(w_*+\log(1+w_*))=0.308934182\ldots\), giving the exponent supremum \(0.250949111\ldots\) in this budget. For \(A<A_*\), use the unique larger width satisfying \(\log(1+w)/(w+\log(1+w))=A\); the supremum there is \(A\log w/\log(1+w)\). This follows because that balancing value of \(a\) is decreasing in \(w\), \(\log w/\log(1+w)\) is increasing, and the unconstrained optimum decreases once \(w>w_*\). All actual sieve exponents remain strictly inside the budget. The same optimized range now works for a power-of-log **number of distinct smallest denominators** outside the corresponding exceptional set.

**Archive draws.** The [Gilbreath-invisible higher-order sieve interactions](https://github.com/eliottcassidy2000/math/commit/9cf88dccfc597f075696d33e8aee93bc20f38412) show why thinning factor tuples would retain hidden dependencies; thinning physical rows is exact at the final average. The [twisted Pollock birthday laws](https://github.com/eliottcassidy2000/math/commit/c8a5a4a807c4f747dcee0e37907f156c3e1afad0) distinguish an event count from collisions in its observed projection. The [speed-independent trapezoid overlap](https://github.com/eliottcassidy2000/math/commit/feab0fdfe007f4ff911e9f6f51883e9bfecb8ba6) offers a separate case where two visible tradeoff parameters reduce to one invariant ratio, as in the Jensen step.


## Reach the optimized exponent up to a log–log factor

One can use the endpoint \(\eta_*(A)\) of the preceding optimized budget, paying only a fixed power of \(L=\log\log X\), instead of losing any fixed power of \(\log X\). Specifically there exists a finite \(B_A\) such that, with
\[
W_*=(\log X)^{\eta_*(A)}L^{-B_A},
\]
outside \(O_A(Xe^{-W_*})\) exceptions every \(p\equiv1\bmod4\) has at least \(\lfloor W_*\rfloor\) distinct certified near-quarter rows in the same window. The endpoint statement is for this existing witness family. It is not a proof of a pure endpoint exponent without the log–log factor.

**Change the first-pool estimate rather than force uniform equidistribution at a lower endpoint.** Choose the optimized \(a,w\) as above, \(c_*=\eta_*(A)/\log w\), so \(c_*w=1-a\) and \(c_*\log(1+w)=a\). Instead of a fixed positive initial log–log exponent, begin the first pool at log–log height \(4\log L\), and take
\[
k=\lfloor c_*L-\rho\log L\rfloor
\]
first pools with width \(w\), for a fixed \(\rho\) satisfying \(\rho w>12\) and \(\rho\log(1+w)>5\). Their primes begin at \(\exp(L^4)\); their largest log-prime is at most \(e^{(1-a)L}L^{4-\rho w}\). In the last pool keep a fixed log–log band strictly between \((1-a)L\) and \((1-\eta_*)L\), possible since \(\eta_*<a\).

The first-pool lower total reciprocal mass is \(w+O(L^{-4})\) by prime reciprocal summation, with no residue restriction. In a specified progression modulo a row residual \(m\asymp e^{aL}\) we only need an **upper** reciprocal mass bound \(O((1+w)/\phi(m))\) in one free pool at a time. [Montgomery–Vaughan's Brun–Titchmarsh inequality](https://doi.org/10.1112/S0025579300004708) gives this by partial summation: throughout the first pools \(\log q\ge L^4\gg\log m\). In computing the total event mass, impose the sole product congruence in the last pool, where ordinary Siegel–Walfisz still works. This separates the purpose of the two estimates. Requiring Siegel–Walfisz in the first pools down to \(\exp(L^4)\) would not be justified for these moduli.

The model mean is \(\gg Lw^k\gg e^{\eta_* L}L^{1-\rho\log w}\). For the intersection sum in Suen, enforcing the congruence in one free pool costs the Brun–Titchmarsh upper factor only once, even when the free pool is among the earliest ones. Summing the shared-subset choices gives the same bound \(O(L(1+w)^k/\phi(m))\) per event, up to a harmless fixed constant (even an additional polynomial factor \(L\) would be absorbed by the chosen margin). Using the elementary uniform bound \(m/\phi(m)\ll\log\log(3m)\), this is \(o(1)\). The unconditional neighbor mass is negligible because of the \(\exp(L^4)\) first endpoint. Each individual row's model mass is \(O(Lw^k/\phi(m))=o(1)\) since \(\eta_*<a\).

For the integer transfer expose only up to \(T_1=\lceil e^{aL}L^3\rceil\) active first-pool primes; their mean is \(O(e^{aL}L)\), so the source's binomial tail is negligible relative to \(e^{-100W_*}\). First-stage floor errors remain \(X^{o(1)}\) since
\[
T_1\log q_{\max}\ll e^L L^{7-\rho w}=o(\log X).
\]
The last-stage floor errors do also, because its top exponent \(\gamma\) is strictly below \(1-\eta_*\) and the truncation has degree \(O(W_*)\). Choose \(B_A>\rho\log w+3\), so the mean is much larger than \(W_*\); the [conditional integer transfer](https://github.com/eliottcassidy2000/math/commit/4e6681c686cbed36ccdbe3467cabcf6df9c5d459) and the row-thinning proof above now apply with \(W_*\). The gain comes from shifting only the *upper* first-pool bound to Brun–Titchmarsh, while preserving the last pool that supplies the actual lower mass.
