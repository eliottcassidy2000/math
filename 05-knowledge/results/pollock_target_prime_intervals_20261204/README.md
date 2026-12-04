# Target-dependent primes for the octahedral scale

Let \(O(u)=(2u^3+u)/3\) and \(D(N)=-4(2+243N^2)\). This note replaces a fixed bank of primes by two explicit moving intervals. **Unconditionally**, for all but \(O(\sqrt X(\log X)^2)\) integers \(N\le X\), the moving rule finds a prime and a scale. **Under GRH for Dirichlet L-functions**, it works at every \(N>e^{1000}\). The resulting seven-term cutoff under GRH is \(e^{531020}\) in all classes, and \(e^{525920}\) in the hard classes \(N\equiv\pm2\bmod5\). This sharpens the [previous bounds and fixed-bank selector](../pollock_two_bound_nets_20261204/README.md); it does not close the universal finite gap.

## 1. What to test at a candidate prime

For \(p>5\), test the single bit \((D(N)/p)=-1\). The cubic \(2u^3+u-3N\) has discriminant \(D(N)\). A nonsquare discriminant gives odd Frobenius on the three roots: the only odd type is a transposition. The third root is therefore fixed and simple, supplying a root of \(O(u)=N\bmod p\) and a unique lift through all higher powers of \(p\). A direct root test is more permissive: it also accepts, for example, complete splitting. The discriminant test suffices here.

Use the form, preferred scale residue \(t\), and inner real interval \((A,B)\) below. The bounds \(A<N/T^3<B\) are stricter than the original geometric windows, so endpoints in the inner window are also admissible.

| \(N\bmod5\) | Form coefficients | \(t\) | \([A,B]\) |
|---|---|---:|---|
| 0, 1, 4 | 19,23,27 | 2, 2, 3 respectively | [75000,78000] |
| 2, 3 | 19,23,31 | 2, 3 respectively | [88000,92000] |

The first search is especially simple: scan primes in
\[
 \left((N/(8 B))^{1/3},\ (N/(8 A))^{1/3}\right],\qquad p\equiv3t\bmod5.
\]
Return the first with the nonsquare bit. Then \(T=2p\) has \(T\equiv t\bmod5\), and meets the real window **by construction**. An additional, smaller search uses \(T=2^k p^2\), with \(k\in\{1,2,3,4\}\) characterized by \(2^k\equiv t\bmod5\) and with \(p\equiv1\bmod5\). It uses the corresponding sixth-root interval. Selecting a p by size alone is not the rule.

For each scale, let \(F=(a,b,c)\), \(r=abc\), \(B_F(T)=2\sum_{w\in F}O(wT)\). For \(i=1,2\) use CRT to find \(u_0\in(0,16T]\) with
\[
 O(u_0)\equiv N-B_F(T)-4T\,(i r^{-1}\bmod4)\pmod{16T}.
\]
The odd-prime part uses the simple root; the 2-adic part uses the bijectivity of \(O\) modulo powers of 2. Of \(u=u_0\) and \(u=u_0+16T\), at least one yields \(M=r(N-B_F(T)-O(u))/(4T)\equiv\pm1\bmod5\). This is a table of five residues for each line; for (19,23,31) see the previous packet and for (19,23,27) run cutoff.js. The two choices of \(i\) ensure different 2-adic squareclasses. The scale and \(u\le32T\) imply \(T^2<M/r<19^3T^2\). The resulting ternary representation therefore gives six positive paired indices and the seventh singleton \(u\).

For the hard classes the earlier packet proves the eligible norm threshold \(\log M\ge350600\) using (19,23,31). For the other three classes reuse the [known (19,23,27) graph](../pollock_trillion_seed_small_form_20261203/README.md), with the improved Euler bound from the previous packet and \(\epsilon=26/10^7\). The four normalized summands in the sufficient test \(2b+b(a_1+a_2+a_3)<1\) have upper logs at most \((-246886,-64524,-66579,-1350)/1000\) at \(L=\log M=354000\), and all the upper bounds decrease thereafter. [Integer interval replay](cutoff.js). Hence the sufficient octahedral thresholds are respectively \(3(350600)/2+20=525920\) and \(3(354000)/2+20=531020\) on \(\log N\).

## 2. Uniform guarantee conditional on GRH, at the required real scale

The key is to ask for a prime in the interval, not for a least nonresidue. Let \(K=\mathbb Q(\sqrt{D(N)})\), \(E=K(\zeta_5)\). The imaginary quadratic field \(K\) is not the real quadratic subfield of \(\mathbb Q(\zeta_5)\), so \(E/\mathbb Q\) has degree 8 and group \(C_2\times C_4\). The desired Frobenius is one element: nontrivial on \(K\), and \(\zeta_5\mapsto\zeta_5^{3t}\). With \(L=\log N\ge1000\), the discriminant satisfies
\[
 \log|\Delta_E|\le \log(125^2(980N^2)^4)<9L.
\]
Indeed the field discriminant of \(K\) divides \(D(N)\), and the products of integral bases give an order of discriminant \(\Delta_K^4 125^2\). As \(E/\mathbb Q\) is abelian, only Dirichlet GRH is used here.

Write \(\alpha,\beta\) for the linear-prime interval endpoints. The integer checks show \(\beta-\alpha>\beta/100\), \(\log\beta<L\), and \(\alpha>e^4\). Use [Grenié–Molteni, Corollary 1.2](https://arxiv.org/abs/1709.07609) at both endpoints. In the count normalized by 8, the main term exceeds \(\beta/(100L)\), and the total endpoint error is less than \(34\sqrt\beta L\): each bracket is at most \(9L+8L\), since \(\log \alpha>4\). Remove possible primes dividing the polynomial discriminant even if they are unramified in the field. Their count in the normalized expression is at most \(8\log|D(N)|/\log2<40L\). Since \(\sqrt\beta\ge e^{(L-14)/6}>10000L^2\), the prime count after removal is still positive. The last elementary inequality follows at \(L=1000\) from the eighth Taylor term at 164 and then from monotonicity. Every prime so obtained passes both the residue and the positive-index scale tests, with no fixed prime bank. Combined with Section 1 this gives the stated conditional bounds.

## 3. Unconditionally, the two moving intervals leave at most a square-root-sized exception set, up to logarithms

Fix a block \([Y,101Y/100]\) and one target residue. For a fixed exponent pair \((k,j)\), take all primes in the common window
\[
 \left((101Y/(100 B\,2^{3k}))^{1/(3j)},
                 (Y/(A\,2^{3k}))^{1/(3j)}\right].
\]
For \((k,j)=(1,1)\) require mod-5 residue \(3t\); for \(j=2\) use \(k\) as in Section 1 and residue 1. Their lengths are a fixed positive fraction of their locations, because \(1.01A<B\). The fixed-modulus prime number theorem gives \(\gg Y^{1/3}/\log Y\) primes in the first set and \(\gg Y^{1/6}/\log Y\) in the second, for sufficiently large \(Y\). Each prime passes the scale test for every target in the block; only the discriminant bit varies.

For each \(p>5\), the polynomial \(D(N)\bmod p\) is a nonsingular quadratic in \(N\). The sum of its Legendre symbols over the field is \(-(\!-972/p)\): the sum of the symbols of \(x^2-d\) for \(d\ne0\) is \(-1\), by counting \((x-y)(x+y)=d\). At most two inputs give zero. At least \((p-3)/2\) inputs therefore give a nonsquare. For the exception set \(S\) the allowed residue count \(\nu_p\) is at most \((p+3)/2\), hence \((p-\nu_p)/\nu_p\ge2/5\).

For clarity the large-sieve argument is as follows. On residues modulo \(p\) put \(g_p=1\) on the allowed set and \(g_p=-\nu_p/(p-\nu_p)\) outside. Its mean is zero and its squared mean norm is \(\nu_p/(p-\nu_p)\). For a product \(q=p_1p_2\), one prime from each band, \(g_q=g_{p_1}g_{p_2}\) is supported in Fourier space only on primitive frequencies \(a/q\); on \(S\) it equals 1. Parseval and Cauchy–Schwarz show that
\[
 \sum_{\gcd(a,q)=1}\left|\sum_{n\in S} e^{2\pi i an/q}\right|^2
 \ \ge\ |S|^2\prod_{p\mid q}\frac{p-\nu_p}{\nu_p}.
\]
There are \(\gg\sqrt Y/(\log Y)^2\) distinct products of these two different scales, and all are \(O(\sqrt Y)\). The [Montgomery–Vaughan large sieve](https://doi.org/10.1112/S0025579300004708) bounds the total on the left by \(O(Y|S|)\), giving \(O(\sqrt Y(\log Y)^2)\) exceptions in the block. Summing the geometric sequence of blocks yields the claimed bound for \(N\le X\). The linear-plus-quadratic scales are deliberate: using only the quadratic scales needs products of three primes and loses another logarithm. This counts **failures of the selector**, not proven failures of Pollock, and its guarantee of seven summands applies after the analytic norm threshold.

## 4. Two checks on what this proves and what it does not

- [An exact witness](witness.js) constructs an \(N\) missing all 61 prior root tests by CRT, yet the quadratic moving window accepts \(p=9292110159246398586881\). A Pocklington certificate uses its known factor \(2^{37}\mid p-1\); the verifier checks the discriminant bit, lift mod \(p^2\), both singleton ports and all positivity margins. Its height is below the new analytic threshold, so this is a scale witness, not a certified seven-row representation.
- The theorem of [Paul Pollack on small prime character nonresidues](https://arxiv.org/abs/1508.05035) does give an unconditional prime with the right bit and \(p\ll_\epsilon N^{1/(2\sqrt e)+\epsilon}\). Use the quadratic character of the imaginary field, inflated to a modulus divisible by \(30|D(N)|\) (take that modulus itself), so that \(p\mid30D(N)\) is excluded. But smallness alone cannot prove the real-window statement. For example for arbitrarily large primes \(p\), take \(k=\lfloor(\log_2 p)/3\rfloor\) and choose \(N\equiv0\bmod p,\ N\equiv2\bmod5\) between \(2H(p2^k)^3\) and \(3H(p2^k)^3\) with \(H=92520\). Then \(N\asymp p^4\) and the root 0 is regular. Every trial \(T=2^a p\) is too small when \(a\le k\) and too big when \(a\ge k+1\), since \(3H/8<87020\); \(p^2\) is itself eventually too big for any \(T=2^a p^j\) with \(j\ge2\). This does not exclude other primes for such \(N\), or show failure of a least-prime rule; it pinpoints why a small-prime bound alone is insufficient.

The next unconditional target is a pointwise interval-prime result for the variable quadratic character \(D(N)\), or an algebraic way to handle the sparse exceptional targets of Section 3. The existing all-residue unconditional cutoff \(e^{938570}\) is unchanged.
