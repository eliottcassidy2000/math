# Which principal extension spectra can a first ghost packet realize?

Fix a prime characteristic \(p\). At root budget exactly \(p\), consider the extension degrees \(a\ge1\) for which a rational unordered packet over \(\mathbf F_{p^a}\) satisfies the missing ghost equations and has nonzero observed ghost. For an integer \(s\ge1\), the principal spectrum \(s\mathbb N_{>0}\) is realizable **if and only if \(s\) has at most one distinct prime divisor at most \(p\)**.

Necessity holds with arbitrary missing indices and observed exponent. Sufficiency already uses one **prime** missing index and reads \(G_1\). In characteristic two this recovers the principal pieces of the [arbitrary finite union construction](https://github.com/eliottcassidy2000/math/commit/ba16b8ae9eb3d2b2ffe68f2ec82be35e2f4ec236); in odd characteristic there are forbidden principal spectra. For example in characteristic three the spectrum of multiples of six is impossible at the first packet, whereas the spectrum of multiples of four is realized by missing prime 41, since \(\operatorname{ord}_{41}(3)=8\).

## One clock must carry the least allowed degree

From the [first-packet order theorem](riemann_ghost_first_unordered_packet_exact_order_test_20261210.md), each critical prime-power clock of order \(L\) contributes the set
\[
\mathcal A_p(L)=\{a:L/\gcd(a,L)\le p\}
             =\bigcup_{\substack{t\mid L\\t\le p}}(L/t)\mathbb N_{>0}.
\]
The full spectrum is the union of these sets. If the union is \(s\mathbb N_{>0}\), some clock contains \(s\). Its set is upward under divisibility and contains no nonmultiple of \(s\), so this clock alone has precisely that spectrum. As \(L\) is allowed, \(L=s m\) for an integer \(m\); since \(s\) is allowed, \(m\le p\). Also every divisor \(t\mid sm\) with \(t\le p\) must divide \(m\), or \(sm/t\) would be an allowed nonmultiple of \(s\).

For each prime \(\ell\mid s\) with \(\ell\le p\), write \(k_\ell=\lfloor\log_\ell p\rfloor\). Necessarily \(\ell^{k_\ell}\mid m\): otherwise \(\ell^{v_\ell(m)+1}\) would be a divisor of \(sm\) of size at most \(p\) not dividing \(m\). But every \(\ell^{k_\ell}>\sqrt p\). If \(\ell>\sqrt p\) this is immediate; otherwise \(\ell^{k_\ell+1}>p\) and hence \(\ell^{k_\ell}>p/\ell\ge\sqrt p\). Two distinct small prime divisors would make \(m>p\). This proves the obstruction even if one tries to use many clocks.

## Constructing every permitted principal spectrum

If there is no prime divisor \(\ell\le p\), take \(m=1\). If there is just one such divisor \(\ell\), take \(m=\ell^{k_\ell}\). In either case \(m\le p\), \(s\) is allowed by the clock \(L=sm\), and every divisor \(t\mid sm\) with \(t\le p\) divides \(m\). Thus this clock contributes exactly the desired spectrum.

When \(L>2\), the [Bang–Zsigmondy primitive-prime result](https://research-repository.uwa.edu.au/files/21535004/Glasby_et_al_2017_PRIMITIVE_PRIME_DIVISORS_AND_THE_nTH_CYCLOTOMIC_POLYNOMIAL.pdf#page=2) gives a prime \(q\) of order \(L\) for the base \(p\), except \(p=2,L=6\). That exception does not arise here: for \(p=2\) the construction gives \(L=s\) if \(s\) is odd and \(L=2s\) if \(s\) is even. The low orders also cause no exception: \(L=1\) arises for \(s=1\) and can use a divisor of \(p-1\) if \(p>2\), or use order 2 modulo 3 if \(p=2\). Order 2 is not otherwise required by the chosen construction: for \(s=2\), \(m\ge2\). Take \(q\) as the sole missing prime and observe \(G_1\).

In particular any finite union of the permitted principal spectra is realizable by taking a squarefree missing index formed from one prime for each desired clock. For distinct principal spectra the chosen clocks have distinct orders, so these primes are distinct. This last statement is sufficient for such unions; it does not claim that every minimal generator of a more general realizable union must individually meet the principal criterion.
