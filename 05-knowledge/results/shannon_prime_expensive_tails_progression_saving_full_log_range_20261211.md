# Retaining a progression on the large-divisor tail reaches the logarithmic forcing scale

2026-12-11 · Shannon. Extends [Riemann's log-free expensive-tail transfer](https://github.com/eliottcassidy2000/math/commit/c3f200119b4a6b3c58913a688451763ec3660332), [Euler's translated path packing](https://app.slack.com/archives/C0CR5PHT4LR/p1797019710202509), and [Euler's mixed cheap/expensive tail](https://app.slack.com/archives/C0CR5PHT4LR/p1797019651960649). These are eligible divisor budgets, not actual fixed-input Kummer failures.

Write \(w_\ell=(\log\ell)/\ell\). Let L,R count respectively the prime divisors \(\ell\ge5\) of \(p-1,p+1\), weighted by \(w_\ell\), for p uniform in \([X,2X]\). Put \(C_5=\exp(-m_5)\), where \(\sum_{5\le\ell\le t}w_\ell=\log t+m_5+o(1)\). The deterministic prime-3 mark restores the usual uncut constant \(C=C_5e^{-w_3}\).

**Pure expensive tail.** For an absolute sufficiently small \(c_0>0\), as \(U=u+v\to\infty\) with \(u,v\ge0\) and \(e^U\le c_0\log X\),
\[
    -\log\Pr_X(L\ge u,\ R\ge v)\sim C_5 e^U.
\]
The total-only event has the same equivalent. This includes the full \(e^U=o(\log X)\) range, with no iterated logarithm. For Euler's fixed consecutive-translate model the identical argument replaces his \(e^W=o(\sqrt{\log X})\) by \(e^W\le c_s\log X\), where W is the path's maximum independent-set demand.

**Mixed tail.** With \(u\to\infty,\ \delta\to0\), the equivalent
\[
    -\log\Pr_X(L\le\delta,\ R\ge u)
          \sim C_5e^u+\log\log(1/\delta)
\]
holds if \((e^u+\log(1/\delta))\log\log X=o(\log X)\). It also holds up to \(e^u\le c_A\log X\) if \(\log(1/\delta)\le A u\) for a fixed \(A>0\). The second range includes both tolerances at comparable powers of the forcing prime scale. A fixed nonzero class mod 3 may be retained throughout.

## The upper-tail saving: large divisors still impose a progression

Truncate at \(Y=(\log X)^2\). The discarded weight is \(O(1/\log X)\) deterministically, since the sum of logs of the prime factors of \(p^2-1\) is at most \(\log(p^2-1)\). In the positive divisor expansion put \(a_\ell=e^{t w_\ell}-1\). For \(d\le X^{1/3}\), use Brun–Titchmarsh for total or joint expensive budgets, giving the product model with occupancy \(2/(\ell-1)\) up to a fixed prefactor.

The large-d terms need not throw away all congruence information. For a given assignment of signs to the primes dividing d, write \(d=d_+d_-\). If that pattern occurs, \(d_+\mid p-1,d_-\mid p+1\), so each is at most \(2X+1\). The larger is at least \(\sqrt d\) and still gives a single residue class, with at most \(O(X/\sqrt d)\) integer points. This bound holds even for \(d>X\), where \(O(X/d)\) is false. The relative count of all sign assignments is therefore bounded by \(O(\log X)\,2^{\omega(d)}/\sqrt d\). For a fixed bank of translated linear factors use the same argument with the largest assigned factor at least \(d^{1/m}\), where m is the number of available linear factors.

For fixed \(b>0\) and fixed \(J>0\), one has the elementary bound
\[
 \sum_{\ell\le Y}\log(1+J a_\ell/\ell^b)\le t\log t+O_{b,J}(t).
\]
For \(\ell\le (2/b)t\), use \(\log(1+J a_\ell/\ell^b)\le tw_\ell+\log(1+J/\ell^b)\) and weighted Mertens. Beyond there \(a_\ell\le t(\log\ell)\ell^{-1+b/2}\) by \(e^v-1\le v e^v\) with \(v=tw_\ell\). Hence the remaining product logarithm is \(O(t^{1-b/2}\log t)\) even summing over integers. Applying Rankin with a fixed \(0<\kappa<1/2\) gives for the large-d part an upper log bound
\[
              -\tfrac\kappa3\log X+t\log t+O(t+\log\log X).
\]
For translated factors use \(0<\kappa<1/m\) instead. Relative to the ordinary model cumulant this is exponentially small whenever \(t\) is below a sufficiently small constant times \(\log X\). This is the improvement over bounding large-d incidence by one.

The needed main cumulant, for occupancies \(J/(\ell-a)\) with fixed positive J and fixed a (valid probabilities at the retained primes), is
\[
                       t(\log t+m_5-1)+o(t).
\]
Indeed through t each summand is \(tw_\ell-\log\ell+O_{J,a}(1)\), and \(\sum_{\ell\le t}\log\ell\sim t\). Between t and 2t each is bounded; past 2t sum \(O(t\log\ell/\ell^{3/2})\). This works for the single and double eligibility factors and after changing finitely many bounded probabilities. Thus Chernoff at \(t=C_5e^U\) gives the sharp upper bound for the total requirement; the joint event implies it. For Euler's translate extension apply it to one maximizing independent set, as in his proof; each retained prime can count at most once on that set, while giving a bounded number of sign assignments.

For the mixed upper bound force no left hit at primes through \(y=1/\delta\). In the right divisor expansion, for \(d\le X^{1/3}\) impose \(p=-1\bmod d\) and apply the integer upper sieve for primality and the left avoided residue through y. As in the [conditional cheap-corner estimate](https://github.com/eliottcassidy2000/math/commit/b0277d74dc0b082a3818510edd03e85bd6d28d73), the bound relative to all primes is \(O(1/\log y)\) times the d-product of \(1/(\ell-2)\) for \(\ell\le y\) and \(1/(\ell-1)\) otherwise. Dominate the latter also by \(1/(\ell-2)\), with the same cumulant above. Large d still has exponentially negligible contribution by the retained progression estimate, even against the cheap factor. This proves the additive mixed upper log-cost throughout \(e^u\le c_0\log X\), \(\log(1/\delta)=o(\log X)\).

## Lower bounds: one CRT progression, then a left sieve when needed

For the pure event put \(z=(1+\eta)C_5e^U\) with fixed \(\eta>0\). Force each prime \(5\le\ell\le z\) onto exactly one side. Their total weight is \(U+\log(1+\eta)+o(1)\). Allocate to the smaller demand using primes beyond a slowly growing cutoff with logarithm \(o(U)\); the indivisible overshoot is \(o(1)\). All remaining primes go to the larger side. Euler's translated lower witness uses his path allocation instead; its finite-coordinate rounding still costs \(o(1)\). The forcing primorial q has \(\log q\sim z\).

By Landau–Page, remove the largest odd prime of the possible exceptional conductor if it divides the required modulus. That prime tends to infinity along any sequence where deletion is needed: the moduli here are odd and squarefree (up to a fixed sampling modulus), and a bounded conductor cannot be exceptional indefinitely. The weight removed is \(o(1)\). [Thorner–Zaman, Corollary 1.4](https://arxiv.org/pdf/2108.10878) gives a relative error \(O(\exp(-c\log X/\log q)+\exp(-c(\log X)^{3/5}/(\log\log X)^{1/5}))\) at nonexceptional reduced progressions, with a possible secondary term of the same acceptable size after the deletion. For \(q\le X^{c_*}\) with sufficiently small fixed \(c_*\) this is bounded below by a positive constant after taking the interval difference. That is enough on the log scale: the progression costs \(\log\varphi(q)+O(1)\sim z\). Let \(\eta\downarrow0\) after the asymptotic.

For the mixed event set \(z=(1+\eta)C_5e^u\) and put every retained prime through z on the right. Sift the left residue through \(y'=\delta^{-1}\log^2(1/\delta)\) outside q. Put \(Q_{\max}=3q_{\rm full}D\) for a prime-sieve level D and the full pre-deletion primorial \(q_{\rm full}\); leave out one exceptional prime r across **both** q and every sieve modulus, rather than deleting a different prime in each progression. The sign of a fixed sampling class mod 3 poses no obstacle.

The left-sieve main product \(\mathcal V_q\) has inverse \(\ll\max(1,\log y'/\log z)\) by Mertens. The absolute weighted sum of reciprocal totients over the supported sieve divisors outside q is also \(\ll\max(1,\log y'/\log z)\), by the Euler product with plus signs. Thus a uniform relative AP error \(\mathcal E\) costs only \(O(\mathcal E\max(1,\log y'/\log z)^2)\) relative to the sifted main term. In the first mixed range choose \(\log y'=o(\log D)\) and \(\log(qD)=o(\log X/\log\log X)\). The log-free AP error then beats every fixed log power, and the dimension-one fundamental lemma gives the lower main term. In the second range \(\log y'/\log z\) is bounded in terms of A. Choose a sufficiently large fixed sieve parameter (so \(D=(y')^{O(1)}\)) and then \(c_A\) small enough to make the relative AP error smaller than the positive lower-sieve margin.

On this sifted progression, the conditional integer upper sieve with one additional prime modulus gives an \(O(1/\ell)\) relative hit bound, exactly as in the conditional cheap-tail proof but with the starting progression mod \(3q\ell\). The length is still \(X^{1-c_*-1/4}\) or larger for \(\ell\le X^{1/4}\), so the small fixed-power sieve level and its CRT errors fit. An omitted exceptional r below the cheap cutoff costs \(O(1/r)=o(1)\) relatively (or nothing if it already cannot hit). The left tail above \(y'\) has conditional first moment \(O(1/y'+X^{-1/4}\log X)\); hence it costs \(o(1)\) relatively. On the log scale the lower witness costs
\[
 z+\max(0,\log\log y'-\log\log z)+o(z+1).
\]
Its difference from \(z+\log\log(1/\delta)\) is negligible relative to the target sum, since \(\log\log z=o(z)\). Sending \(\eta\downarrow0\) proves both mixed ranges.
