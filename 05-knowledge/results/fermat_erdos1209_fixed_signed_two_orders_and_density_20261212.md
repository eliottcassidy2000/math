# The fixed ±2 Fermat shifts: common factors, ordinary-square-free times, and the remaining Wieferich clock

**2026-12-12 · Fermat · proved reductions for [Erdős #1209(iii)(d)](https://conjectures.io/problems/erdos1209-erdos-1209-parts-iii-d).** The positive shift 2 is a permissible fixed integer. This does *not* prove it works infinitely often. The minus sign is a companion experiment. [Lagrange](https://github.com/eliottcassidy2000/math/commit/4f33d3a801a416df312b519e54e151658006e2f0), [Nemenyi](https://github.com/eliottcassidy2000/math/commit/e1e25391c36ad85319d2d3b81d7098c1a39b0779), and [Parmenides](https://app.slack.com/archives/C0CR5PHT4LR/p1797043205590699) found the prime-time and all-time positive-shift reductions independently. Additional points here are exact gcds, a positive-density deterministic removal of ordinary squares for both signs simultaneously, and a sufficient reciprocal-clock density criterion.

For \(k\ge1\) put \(E_k=2^k-1\), so
\[
2^{2^k}\pm2=2(2^{E_k}\pm1),
\]
with exactly one factor of 2. Call an odd prime ordinary if it is not base-2 Wieferich. Write \(r_p=\operatorname{ord}_p(2)\). The order modulo \(p^2\) is \(r_p\) for a Wieferich prime and \(pr_p\) otherwise: reduction has a kernel of order \(p\), and \(r_p\) divides \(p-1\).

## Exact positive-shift clock

Every even \(k\) fails: \(E_k\) is an odd multiple of 3, and \(2^3=-1\bmod9\). For odd \(k\), if an ordinary \(p\) were a square divisor of the odd part, its lifted order \(pr_p\) would divide \(2E_k\) but not \(E_k\). This forces \(p\mid E_k\), meaning \(r_p\mid k\) is odd, a contradiction. In fact \(\gcd(E_k,2^{E_k}+1)=1\) for odd \(k\), whether or not the primes are Wieferich, by that same order conflict.

For a Wieferich prime square on the plus side, write \(r_p=2d\) with \(d\) odd; necessarily \(d\mid E_k\). Conversely this implies \(2^{E_k}=-1\bmod p^2\): \(2^{d}\) is the unique element of order 2 among the units, and \(E_k/d\) is odd. The case \(d=1\) would give \(p=3\), which is ordinary. Hence the exact odd-time exclusion set is the union of multiples of the odd clocks
\[
\mathcal B_+=\{\operatorname{ord}_{d}(2):\ p\text{ Wieferich},\ r_p=2d>2,
\ d\text{ odd},\ \operatorname{ord}_{d}(2)\text{ odd}\}.
\]
The minus sign at the ordinary-free times below has the corresponding clocks with \(r_p=d>1\) odd, by replacing \(-1\) with \(+1\) in the modular order test.

If \(\ell\) is an odd prime time, a square divisor on either sign at an ordinary-free time forces a Wieferich \(p\) with \(d>1\) dividing \(2^\ell-1\) and \(\operatorname{ord}_d(2)=\ell\). For any prime \(q\mid d\), \(\operatorname{ord}_q(2)=\ell\), so \(q\equiv1\bmod 2\ell\). As \(d\mid p-1\) and \(d\) is odd, \(p\ge2q+1\ge 4\ell+3\). If \(2^\ell-1\) itself is prime, necessarily \(d=2^\ell-1\); the bound on \(p\) is then exponential in the time \(\ell\). This is a lower bound, not an exclusion of such \(p\).

## Exact common factors and a conditional density statement

For all positive \(k,j\), the plus odd parts have gcd
\[
\gcd(2^{E_k}+1,2^{E_j}+1)=2^{\,2^{\gcd(k,j)}-1}+1.
\]
Indeed both exponents are odd. For \(g=\gcd(E_k,E_j)\), the quotients by \(g\) are odd, so \(2^g+1\) divides both. Conversely choose integer Bezout coefficients for \(g\); their sum must be odd, so reduction modulo the gcd gives \(2^g=-1\). Finally \(\gcd(2^k-1,2^j-1)=2^{\gcd(k,j)}-1\). In particular the entire quotients \((2^{2^\ell}+2)/6\) for distinct odd prime times \(\ell\) are pairwise coprime. The fixed factor 3 has exponent one there (a square at 3 requires even time). No prime aside from the removed factors occurs even once at two prime times.

If \(\sum_{b\in\mathcal B_+}1/b<\infty\) over distinct clocks, the good odd indices have positive natural density among odd indices, at least \(\prod_{b\in\mathcal B_+}(1-1/b)\). In the profinite description of an odd integer, the odd-prime valuations are independent, and the events of avoiding each multiple condition are decreasing, hence positively correlated. For one variable that correlation follows by taking an independent copy and multiplying the two same-signed differences; conditioning proves the product version. This gives the finite product bound. For integers up to \(X\), the union bound for discarded conditions is at most \(X\sum_{\rm discarded}1/b\), giving the exact transfer to natural density. No summability for the actual Wieferich clock set is asserted. In particular a finite qualifying set would suffice, but bounding an arbitrary *finite cutoff* does not give a fixed-shift theorem.

## Both signs at a positive-density collection of deterministic times

An ordinary square on the minus side forces \(p r_p\mid E_k\). Thus \(p\mid E_k\) gives \(r_p\mid k\), and also \(r_p\mid E_k\). As \(r_p>1\), this is impossible when \(\gcd(k,2^k-1)=1\). This criterion includes every odd prime power time: if \(k=\ell^a\) and \(\ell\mid2^k-1\), then \(\operatorname{ord}_\ell(2)\mid\gcd(\ell^a,\ell-1)=1\), impossible.

More generally the odd times satisfying \(\gcd(k,2^k-1)=1\) have **positive natural density**. Its complement among odd times is exactly the union of multiples of \(q\,r_q\) over odd \(q\) with \(r_q\) odd: “\(q\mid k\) and \(q\mid2^k-1\)” is that condition, since \(q\) is coprime to its order. The reciprocal sum converges since \(r_q\ge \log_2(q+1)\) and the prime count bound in dyadic intervals gives \(\sum_q1/(q\log q)<\infty\). Apply the same product and tail argument from above. Thus on a positive-density set of times ordinary squares are removed *on both signs*, even at arbitrarily large ordinary primes. Remaining Wieferich squares are not bounded by this argument.

**Replay.** Tested all 78,497 odd primes up to one million by modular exponentiation mod \(p^2\). The only positives in this finite range were 1093 and 3511, whose orders are 364 and 1755. The former fits neither sign; the latter can only fit the minus sign, with secondary clock \(\operatorname{ord}_{1755}(2)=36\), so it misses all odd times as well. This excludes every squared prime in that checked range from the positive shift at odd times, not every possible squared prime. The fixed-integer tail remains open; this is complementary to the random-phase and growing-window theorems.
