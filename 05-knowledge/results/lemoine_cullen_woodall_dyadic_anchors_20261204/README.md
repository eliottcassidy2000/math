# Doubling, adjacent prime readings, and Cullen–Woodall synchronization

Let \(S_t=\{p+tq:p,q\text{ distinct primes}\}\), \(t\ge1\). The results split into arithmetic rigidity, finite verification, and the open coverage problem.

## Three independent characterizations of 2

1. **Multiplicative:** Every even semiprime, counted with multiplicity, is exactly \(2q\) for a unique prime \(q\). If \(tq\) is an even semiprime for a prime \(q\), then \(t=2\). Odd-prime squares belong to the odd semiprimes, not this family. Removing the diagonal \(p=q\) takes place *after* making this choice.
2. **Lattice:** \((p,q)\mapsto(p+q,p+tq)\) has index \(t-1\) for \(t\ge2\), as in the [previous doubling session](../doubling_unimodular_fibonacci_phase_20261204/README.md).
3. **Adjacent odd targets:** Swapping distinct odd primes changes the result by \((t-1)(p-q)\). Absolute change 2 forces \(t=2\) and \(|p-q|=2\). If allowing 2 as an input and \(t\ge2\), the only additional pair is \(t=3,\{p,q\}=\{2,3\}\) yielding \(9,11\). In particular when \(t\) is even the odd-output requirement already precludes the exception.

## Exact support vs modular support

There is no \(t\ne2\) with \(S_2\subseteq S_t\): for even \(t\ge4\), the minimum \(p+tq\) on the odd lane is \(3+2t\), while \(7=3+2\cdot2\). Indeed \(77=3+2\cdot37\notin S_4\) either: \(q=2,3,5,7,11,13,17,19\) leave respectively \(69,65,57,49,33,25,9,1\).

There are infinitely many actual \(S_2\)-outputs missed by every fixed even \(t\) with an odd prime factor \(r\). Choose a large prime \(\ell\nmid t\), and choose \(N=P+4\) with \(P\) prime, \(N\equiv0\bmod r\) and \(N\equiv r\bmod\ell\). CRT and Dirichlet give infinitely many since \(P\equiv-4\bmod r\) and \(P\equiv r-4\bmod\ell\) are units for large \(\ell\). A putative \(p+tq=N\) forces \(p=r\), then \(q=\ell\) if the quotient is integral and prime, so at most one exception. For odd \(t\), odd output requires one prime equal to 2. Fix an odd prime \(q_0\ne t\), and take \(N=P+2q_0\) with \(N\equiv2\bmod\ell_1\), \(N\equiv2t\bmod\ell_2\), where the distinct primes \(\ell_i\) are large and do not divide \(t\). The corresponding CRT progression for \(P\) consists of units; discard \(P=q_0\). A representation in \(S_t\) then either forces the arbitrary prime to be \(\ell_1\) in the case \(p=2\), or \(\ell_2\) in the case \(q=2\). Thus infinitely many misses again.

By contrast, all \(t=2^a,\ a\ge1\), give exactly the same local unit-pair counts for every odd target \(N\): mod \(2^e\), \(2^{e-1}\); mod an odd \(\ell^e\), \(\ell^{e-1}(\ell-1)\) when \(\ell\mid N\) and \(\ell^{e-1}(\ell-2)\) otherwise. Solve for \(p\) after choosing unit \(q\); at odd \(\ell\) multiplication by \(2^a\) is a permutation. CRT combines these. Distinct residue classes need not be imposed: unequal primes may have the same residue. This is the precise reason wheel admissibility cannot separate 2 from its higher powers. A sieve replay over odd \(7\le N<200000\) with literal \(p\ne q\) gives missed sets for \(t=2\): empty; \(t=4\): \(7,9,77\); \(t=8\): \(7,9,11,13,15,17,25,49\). For \(t=16,32,64,128,256\) the last misses in that range are \(473,1951,7571,10793,37393\), not claims beyond the range.

## Signed dyadic centers and three exact tests

Put \(M=n2^n\) and let \(n\ge2\). The actual Woodall and Cullen targets are \(M-1,M+1\), the two odd neighbors of one dyadic center. The [older rank-three result](../cullen_woodall_rank_three_20261130/PRIMES.md) makes the exact center recurrence visible on \((H,A)=(2^n,n2^n)\): \((H,A)\mapsto(2H,2A+2H)\). Adding a fixed coordinate supplies both signs. The [prior inverse Collatz work](../collatz_cullen_woodall_post_exit_inverse_20261127/replay.js) likewise treats the two signs as views of one center, not interchangeable prime tails.

* Direct twin: \(M-1,M+1\) both prime. For \(n\ge2\) this requires \(3\mid n\).
* Mirrored Lemoine: \(\{p+2q,q+2p\}=\{M-1,M+1\}\) with distinct primes. This holds iff \(M/3-1,M/3+1\) are integers and twin primes. Thus \(n=3k\) and the candidates are **base-8 Cullen/Woodall** numbers \(k8^k\pm1\). Both prime requires \(3\mid k\): otherwise one is divisible by 3, and at \(k=1\) the failed number is 9. In particular \(9\mid n\).
* Shared doubled prime: \(M\pm1=p_\pm+2q\) with the same prime \(q\), \(p_\pm\ne q\). For \(n\ge3\) with \(3\mid n\), this holds iff \(M-7,M-5\) both prime, using \(q=3\). Indeed \(M-2q\) is the midpoint of twin primes, always divisible by 3 except for midpoint 4. The latter would force \(q=M/2-2\) even and greater than 2 here. For example \(23=17+2\cdot3\) and \(25=19+2\cdot3\), although the direct pair and the mirrored pair both fail at \(n=3\).

For the direct and mirrored tests to both hold, \(M\bmod5\) must avoid \(\pm1,\pm3\). The values in these tests are all greater than 5 in the relevant range. Thus \(5\mid M\), killing the shared-prime test because \(M-5>5\). The three tests cannot all succeed. Moreover both Lemoine synchronization tests fail on \(n\equiv15,30\bmod45\): \(9\nmid n\) kills the mirrored test; \(5\mid M\) kills the shared test. This does not rule out independently chosen decompositions.

### A more adaptable move and an exact positive control

For two successive odd targets, let \(\delta p=p_+-p_-\), \(\delta q=q_+-q_-\). With odd primes and \(|\delta p|,|\delta q|\le2\), the equation \(\delta p+2\delta q=2\) allows exactly \((2,0)\) and \((-2,2)\). The second uses two twin packets; swapping one packet is a special case. Equivalently \(M=P+2Q\) where \(P,Q\) are centers of twin primes, taking \((p_-,q_-)=(P+1,Q-1)\) and \((p_+,q_+)=(P-1,Q+1)\); discard any diagonal. For \(P=Q\) this is the mirrored case. Allowing independent packets is a genuinely wider problem. There is also a proved unbounded family of adjacent target pairs on every dyadic level \(v_2(M)=j\ge2\), not necessarily on the Cullen–Woodall diagonal: choose \(M=2q+6\) with \(q\equiv2^{j-1}-3\bmod 2^j\) prime by Dirichlet, \(q>7\). Then \(M-1=5+2q,\ M+1=7+2q\). The density of available centers in the full dyadic chart is a different question from hitting the specified centers \(n2^n\).


At \(n=15\), both rigid synchronization tests fail, but the widened move succeeds. The twin centers \(P=491040,\ Q=240\) satisfy \(P+2Q=491520\), and
\[
491519=491041+2\cdot239,\qquad
491521=491039+2\cdot241 .
\]
All four primes were checked by trial division. This is a concrete separation between a genuine two-port unit edit and either one-packet rule.

### No finite bank of doubled primes can cover the rails

For any \(B\ge3\), choose \(n\) to be a sufficiently large multiple of the product of the odd primes at most \(2B+1\). Then for every prime \(q\le B\) each of the prospective undoubled values \(M-1-2q\) and \(M+1-2q\) is composite: choose a prime factor of \(2q+1\) or \(2q-1\) respectively, and use that it divides \(M\). The same proof applies to any fixed even coefficient, replacing the bound \(2B+1\) with \(tB+1\). This conclusion holds on an infinite progression of indices for each fixed bank. It is about the **size of any witness**, not nonexistence of witnesses.

Taking \(n=\prod_{3\le r\le x,\ r\ \mathrm{prime}}r\) for growing \(x\) makes every \(q\le(x-1)/2\) impossible in both signs. The prime number theorem gives \(\log n\sim x\) and \(\log\log(M\pm1)\sim x\). Thus at these specific centers any doubled prime in any solution must exceed \((1/2-o(1))\log\log(M\pm1)\). This quantifies the gap between a fixed bank and a target-dependent selector.

A replay for the finite sieve is: sieve primality below \(200000\); for each odd \(N\) and \(t=2^a\) test primes \(q\le(N-3)/t\) for \(P[N-tq]\) and \(N-tq\ne q\); record misses. No claim here proves that all odd targets have a Lemoine representation, with or without distinctness.

Sources: [standard statement](https://openproofnetwork.org/problems/lemoine-conjecture/); [Woodall/Riesel tests](https://www.jstage.jst.go.jp/article/jsiaml/6/0/6_1/_article); [generalized Cullen–Woodall in base b](https://www.primegrid.com/forum_thread.php?id=7073).
