# A linear-logarithm composite guard for prescribed prime runs

The [wheel-to-run transfer](https://github.com/eliottcassidy2000/math/blob/56a71acff1c51dd2c08a3c004b1d6a0df4d7cd8f/research/gilbreath-wheel-transfer-actual-prime-runs-and-converse.md) and the [two-shoulder construction](https://github.com/eliottcassidy2000/math/blob/e4239e02f0728fbbbae6b2c122f333019731987f/research/gilbreath_two_hot_boundaries_actual_primes_every_short_interval_20261214.md) distinguish admissibility, compositeness of the omitted sites, and simultaneous primality of the retained ones. Here is a uniform upper bound on the second cost for *any* admissible constellation, including the long four-phase rails of exponentially large diameter.

**Theorem.** Let \(H\subset[0,W]\cap\mathbb Z\) be admissible, contain both endpoints, and have \(k=o(\log W\log\log W)\) members. For all large \(W\) there is a squarefree \(M\) and an integer \(b\bmod M\) such that
\[
 \gcd(b+h,M)=1\quad(h\in H),\qquad
 \gcd(b+j,M)>1\quad(j\in[0,W]\setminus H), 
 \qquad
 \log M\le(e^{-\gamma}+o(1))W .
\]
Here \(\gamma\) is Euler's constant and the estimate is uniform with the indicated \(o\)-condition. The prime factors that divide any particular forbidden translate are bounded, so every sufficiently large starting point in this residue has no extra prime in the window. Giving each missing site a fresh congruence without a first sieve instead costs order \(W\log W\).

## Average the collision tail rather than its worst site

Use \(y=\tfrac14\log W\), \(Y=W/(\log W)^2\) and \(P=\prod_{p\le y}p=W^{1/4+o(1)}\). Write \(\nu_p\) for the occupied residues of \(H\) at \(p\). Independently choose each \(b\bmod p\), \(p\le Y\), uniformly among residues that do not kill a retained offset. For \(j\notin H\), the survival probability at \(p\) is \(1\) if \(j\bmod p\) is already occupied by \(H\), and \(1-(p-\nu_p)^{-1}\) otherwise. Divide this probability by \(1-1/p\) and call the result \(R_p(j)\). It is nonnegative, has average exactly 1 over a full \(p\)-clock, and is at most 1 off the occupied residues. This is the local ratio in [Pintz's extension singular series](https://arxiv.org/abs/1004.1084). Here it is used for the finite guard and the tail is averaged in the *same weighted CRT frame*.

Set \(f(j)=\prod_{p\le y}R_p(j)\); it is nonnegative with total mass \(P\) on one period. In particular \(\sum_{0\le j\le W} f(j)=W+O(P+1)\). For \(p>y\) let \(A_p\) be the occupied classes. Multiplying by the tail can only increase the bound if we discard every factor \(\le1\), so
\[
 \prod_{y<p\le Y}R_p(j)
 \le L(j)=\prod_{\substack{p>y\\p\mid\Delta_j}}(1-1/p)^{-1},
 \qquad \Delta_j=\prod_{h\in H}|j-h|\ne0 .
\]
The product on the right is bounded uniformly: let \(Z=(\log W)^3\). From \(y\) to \(Z\) use the full Mertens ratio, bounded by a constant. Beyond \(Z\), \(\sum_{p\mid\Delta_j,p>Z}1/p\le k\log W/(Z\log Z)=o(1)\). Consequently \(L(j)-1\ll\sum_{p>y,p\mid\Delta_j}1/p\).

For \(y<p\le Z\), CRT in the two coordinates \(P,p\) gives
\[
 \sum_{0\le j\le W}f(j)\mathbf1_{j\bmod p\in A_p}
 \le \nu_p(W/p+P+1).
\]
This follows by splitting into \(P\)-classes, counting at most \(W/(Pp)+1\) points for each allowed residue mod \(p\), and using the total mass \(P\). Thus the weighted cost of the entire collision tail, summed only over \(j\notin H\), is
\[
 \ll W k\sum_{p>y}p^{-2}
       + k(P+1)\sum_{p\le Z}p^{-1}
       + o(W)
   = o(W).
\]
In the last step \(\sum_{p>y}p^{-2}\ll1/(y\log y)\); the assumed growth condition is precisely enough for this term. We have proved
\(\sum_{j\notin H}\prod_{p\le Y}R_p(j)\le(1+o(1))W\).
There is no independence approximation across the omitted sites.

## Build the modulus and identify the remaining prime input

Mertens' product theorem now bounds the expected number of unguarded omitted sites by \((e^{-\gamma}+o(1))W/\log W\). Some simultaneous choice of the small-prime residues achieves this upper bound; the finite search can also choose each prime greedily by conditional expectation. Give each surviving site its own fresh prime in \((W,2W]\) and specify that residue to kill it. Their number is available by the prime number theorem (\(e^{-\gamma}<1\)), and none can divide the difference from a designated site. The log cost of the initial bank is \(O(Y)=o(W)\); each fresh prime costs \(\log W+O(1)\). This gives the claimed upper bound for \(\log M\).

For fixed \(H\), the positive linear forms \(Mm+b+h\) are admissible: primes dividing \(M\) are guarded, and primes not dividing \(M\) see the original tuple up to an affine change. **Dickson's conjecture** then gives actual consecutive primes at every designated offset infinitely often on the progression. This does not itself bound their first occurrence. To see exactly what a quantitative input would buy, suppose an independent progression-tuple theorem put a simultaneous prime value at an index \(m\le M^C\), beyond the guard primes, with one absolute \(C\) over this growing family. Then the largest prime in the witnessed run would be at most \(\exp((C+1)(e^{-\gamma}+o(1))W)\). Without such uniform primality, the result is a constructive upper bound only on the guard modulus. [Banks–Freiberg–Turnage-Butterbaugh](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/167/3/83188/consecutive-primes-in-tuples) can produce a consecutive subset of a sufficiently large admissible bank, but does not guarantee that every premarked rail site is prime.

For a length-\(n\) admissible four-phase rail with diameter \(W=\exp(\Theta(n))\), the protected count is \(k=n=O(\log W)\), so the result applies in the actual wheel growth regime. This supplies the reverse transfer from the local rail to an economical progression without claiming to solve its remaining simultaneous-prime problem.

Archive routes: the [two-shoulder front](https://github.com/eliottcassidy2000/math/blob/e4239e02f0728fbbbae6b2c122f333019731987f/research/gilbreath_two_hot_boundaries_actual_primes_every_short_interval_20261214.md) uses a special smooth exceptional set; the [A203069 prime rectangle](https://github.com/eliottcassidy2000/math/blob/e4239e02f0728fbbbae6b2c122f333019731987f/research/a203069_analytic_bounded_displacement_prime_rectangle_bootstrap.md) separates positive tuple data from negative signs imposed by omitted positions; the [mod-192 Collatz inverse automaton](https://github.com/eliottcassidy2000/math/blob/800aff7c1ba909687fb7e56230d2d97531b7ca78/05-knowledge/results/collatz_procgen_20260924_inverse_tree_mod192.md) is a control for why the mark must be transported in a common residue frame.

## Forward direction: use the dense interval theorem, not just its maximum gap

There is also a stronger upper bound on the *span* of an actual run. Let a family of consecutive-prime templates have first prime \(x\), length \(n\) and a marked gap parameter \(g\). Suppose (as in the alternating and four-phase cases) that the first gap is \(2g\), the wheel forces \(g\ge\exp(cn)\) for a fixed \(c>0\) once \(n\) is large and small-prime exceptions have been ruled out, and the total span is at least \(2g(n-2)\). Then for all sufficiently large \(x\),
\[
 p_{\rm last}-x < x^{21/40},\qquad
 \log g+\log\bigl(2(n-2)\bigr)<\frac{21}{40}\log x \quad(n>2).
\]
Indeed [Baker–Harman–Pintz, end of §5](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) gives more than \(0.09x^{21/40}/\log x\) primes between \(x\) and \(x+x^{21/40}\). One prime in that interval already gives \(2g=O(x^{21/40})\) and hence \(n=O(\log x)\) by the wheel. If the run reached the far end of that interval, all of its primes would have to be members of the run by consecutiveness, contradicting that logarithmic count. The mark matters: an admissible prime tuple need not contain every intervening prime, so this stronger span bound cannot be obtained from the tuple alone.

In particular if \(G(n)\) is the exact wheel minimum for the marked family, one may now rule out every length with \(2(n-2)G(n)\ge x^{21/40}\), rather than just lengths with \(2G(n)>x^{21/40}\). This gains a factor of order \(n\) in the first-start height test. The leading constants in the logarithmic length caps are unchanged; no \(\log\log x\) second term is asserted independently of errors in the wheel minimum.

## A second reverse transfer avoids a progression theorem entirely

The same weighted-tail calculation also proves the full singular-series upper bound
\[
 \sum_{j\in[0,W]\setminus H}\mathfrak S(H\cup\{j\})
 \le (1+o(1))W\,\mathfrak S(H)
\]
under the same condition on \(k\): use the Euler-product ratio over *all* primes rather than stopping at \(Y\). The bound by \(f(j)L(j)\) is unchanged, and all large-tail terms were already included. This is an upper bound only; the tail may contain extra local zeros when the protected bank is large.

Write \(N_H(X)\) for the ordinary tuple count of translations \(x\in[X,2X]\), and \(C_H(X)\) for the count of actual consecutive-prime occurrences of exactly that template. The elementary inequality
\[
 N_H(X)-\sum_{j\notin H,\ 0\le j\le W}N_{H\cup\{j\}}(X)
 \le C_H(X)\le N_H(X)
\]
loses no hypotheses about the unmarked offsets. Thus a tuple lower bound \(N_H(X)\ge c_k\mathfrak S(H)X/(\log X)^k\), together with uniform upper bounds \(N_{H\cup\{j\}}(X)\le C_{k+1}\mathfrak S(H\cup\{j\})X/(\log X)^{k+1}\), proves existence whenever
\[
 (1+o(1))C_{k+1}W<c_k\log X .
\]
In the inadmissible extended case the upper bound zero is automatic once \(X\) exceeds its veto prime. This route needs only a lower bound for the *one specified positive tuple* and upper bounds for one-site extensions, not simultaneous prime asymptotics in the guard progression. In particular a fixed-width template with the usual fixed-tuple lower bound and fixed-dimensional upper sieve has asymptotically the same ordinary and consecutive tuple counts. In the growing regime control of the constants and the required ordinary lower bound remain substantive.
