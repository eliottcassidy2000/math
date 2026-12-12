# Erdős #25: smaller witnesses price complete prime-product quotas

**Proved, restricted.** For every complete \(k\)-prime-product bank with coherent arbitrary residues, its activated count at every cutoff is bounded by the cheapest lower-order subset witness. That bound goes uniformly to zero with the bank's Haar width. The method also prices complete quotas across disjoint prime colours, where the bank is usually incomplete as a bank of all products of its total rank. It gives infinite delayed banks of natural density equal to Haar width even with divergent row reciprocal mass, no common integer phase, and unbounded exact laminar-packet cost. The unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25) remains open.

## 1. The exact cutoff inequality

Let \(P\) be a finite set of distinct primes. For each \(p\in P\) choose an arbitrary residue \(a_p\bmod p\), called coherent because the same mark is used in every row employing \(p\). For \(1\le k\le |P|\), include one row for every \(k\)-subset \(K\subset P\), with modulus \(m_K=\prod_{p\in K}p\), its CRT residue, and any finite delay \(T_K\ge m_K\). Let \(A(X)\) be the number of positive activated hits through \(X\), counted without repetition. Define
\[
 e_j=\sum_{\substack{J\subset P\\ |J|=j}}\frac1{m_J},
 \qquad \beta(P,k)=\min\!\left(1,\min_{1\le j\le k}\frac{e_j}{\binom{k}{j}}\right).
\]
Then \(A(X)\le X\beta(P,k)\). Indeed an actual hit from row \(K\) certifies every \(j\)-subset \(J\) of \(K\), and the integer is not earlier than the clock \(m_J\) of any witness. The delayed residue for \(J\) has at most \(X/m_J\) positive members through \(X\), including when its residue is zero. Count integer–witness pairs and divide by \(\binom{k}{j}\). There is no additive boundary term. No independence on the sampled integers is assumed. This is a uniform-weight divisor cover, but its bound depends on the witness order \(j\), not on any compatible-pair packet condition.

## 2. Uniform small-width transfer

Let \(\lambda=\sum_{p\in P}1/p\). The Haar width is \(\delta=\Pr(Y\ge k)\), where \(Y\) is the sum of independent Bernoulli variables of means \(1/p\). For \(0<\delta<1\) the witness bill satisfies the conservative absolute bound
\[
             \beta(P,k)\ll (1+\log(1/\delta))^{-1/96}.
\]
No optimality of the exponent is claimed.

To prove this, write \(L=\log(1/\delta)\) and suppose \(L\) is sufficiently large. If \(\lambda\le L/4\), use \(j=k\). The exact \(k\)-hit probability is at least \(e_k\prod_p(1-1/p)\), since in the odds expansion each \(1/(p-1)\ge1/p\). Also \(\prod_p(1-1/p)\ge e^{-2\lambda}\), because \(1/p\le1/2\). Thus \(e_k\le e^{-L/2}\).

Otherwise the variance \(\sigma^2\) of \(Y\) is between \(\lambda/2\) and \(\lambda\). The sum of third absolute centered moments is at most \(\sigma^2\). The [non-iid Berry–Esseen inequality](https://arxiv.org/abs/2602.06234), at \(z=(k-1-\lambda)/\sigma\), gives \(\overline\Phi(z)\le\delta+O(\lambda^{-1/2})\ll L^{-1/2}\). For all sufficiently large \(L\) this forces \(z\ge\frac12\sqrt{\log L}\): the normal tail there exceeds a constant times \(\exp[-(\frac12\sqrt{\log L}+1)^2/2]\) by integrating over the next unit interval. Put \(h=k-\lambda\); then \(h\ge\sqrt{\lambda\log L}/(2\sqrt2)\). Choose \(j=\lfloor h/2\rfloor\). The moment comparison is
\[
 \frac{e_j}{\binom{k}{j}}\le
       \left(\frac{\lambda}{k-j+1}\right)^j
        \le \exp\!\left(-\frac{jh}{2k}\right).
\]
The first inequality uses \(j!e_j\le\lambda^j\); the second uses \(k-j+1-\lambda\ge h/2\) and \(k-j+1\le k\). Here \(j\ge h/3\) for the large \(L\) in question. If \(h\le\lambda\), then \(h^2/k\ge (\log L)/16\); if \(h>\lambda\), then \(h^2/k\ge h/2>L/8\). Both give the claimed power. The assertion for bounded \(L\) follows by adjusting the constant. This does not promise a count bounded by a fixed multiple of Haar width; [the aligned quota calculations](erdos25_aligned_prime_harmonic_gamma_defect_erdos_20261212.md) concern different, more precise asymptotics for a specific family.

## 3. An incomplete-bank extension: fixed colour quotas

Partition a finite prime pool into disjoint labelled pools \(P_1,\ldots,P_d\). Keep exactly the rows selecting \(k_i\) primes from each \(P_i\), with coherent marks and arbitrary legal delays. A zero quota can be omitted. The union's Haar width is \(\prod_i\delta_i\), where \(\delta_i\) is the local threshold width, by independence across prime coordinates. An actual hit certifies \(\prod_i\binom{k_i}{j_i}\) smaller witnesses with \(j_i\) primes of colour \(i\), and the bill factors across colours. Its cutoff density is therefore at most \(\prod_i\beta(P_i,k_i)\): one may choose \(j_i=0\) in a colour to obtain its trivial factor 1. For fixed \(d\) this product tends uniformly to zero with total width, since some \(\delta_i\le\delta^{1/d}\). A union of at most a fixed number of such quota types inherits a uniform small-width bound by summing, even if the types overlap. Arbitrary incomplete banks are not covered by this declaration. For row-dependent residues there is still an exact finite-cutoff variant: if \(L_J\) is the number of different marked residues induced on a smaller witness \(J\) by the actual rank-\(k\) rows, the bound is \(\binom{k}{j}^{-1}\sum_{|J|=j}L_J/m_J\). This follows from the same incidence count on labelled witnesses; no conclusion from Haar width alone is claimed with arbitrary multiplicities.

In a fixed fiber modulo \(Q\), the primes dividing \(Q\) are forced matches or forced misses. In each colour the Haar quota reduces by the number of forced matches, down to zero. Any compatible activated hit still certifies the required smaller witnesses from nonfixed primes, whose clocks are legitimate in the original integers. For a fixed divisor witness \(d\) in the remaining primes, the original fiber witness is one progression modulo \(Qd\), with threshold \(n\ge d\). Its normalized count tends to \(1/(Qd)\), and is uniformly at most \(2/d\). Thus a countable union of banks in that fiber with summable witness bills has an asymptotic upper bound of \((1/Q)\) times their sum. This is an asymptotic discount only. One may use these bills in the [low-fiber transfer](erdos25_conditional_fiber_fractional_energy_erdos_20261212.md) if the average truncated bill tends to zero on low fibers. The moment estimate alone does not guarantee that condition.

## 4. A delayed infinite example with no bounded packet budget

Any countable union of finite banks as in §1 or §3 has natural density equal to its Haar width if their witness bills are summable. Finite unions are eventually periodic. The uniform finite-cutoff error in discarding banks beyond a prefix is bounded by the tail sum, regardless of overlap between banks. Haar width of finite prefixes increases to the full width, completing the squeeze.

To separate this from the earlier sufficient hypotheses, make disjoint finite pools indexed by \(b\ge1\), of rank \(k=4b\). Choose each prime \(>100k^2\) and take enough of them to make \(\lambda\in[k/2-1/4,k/2]\). This is possible by divergence of prime reciprocals and taking the first crossing of the lower bound, where each summand is smaller than \(1/4\). Use coherent marks all zero in even pools and all one in odd pools. No integer can satisfy all the marks. Moduli across distinct pools are distinct. Choosing \(j=b\) gives
\[
       \beta(P,k)\le \left(\frac{\lambda}{k-b+1}\right)^b\le(2/3)^b.
\]
Yet the full row reciprocal sum in a pool is \(e_k\). If \(k\) primes are drawn independently with probabilities \(1/(p\lambda)\), then \(k!e_k/\lambda^k\) is the probability they are all different. The probability of a collision is at most \(\binom{k}{2}/(\lambda\min P)<0.01\). Consequently \(e_k\ge0.99\lambda^k/k!\gg(e/2)^k/\sqrt{k}\); the infinite reciprocal sum diverges.

Within each pool the [packet obstruction from the complete Boolean bank](erdos25_overlapping_laminar_packets_erdos_20261212.md) still applies: it uses only coherence of the marks. For any proposed fixed packet budget, eventually all pool primes exceed it. In any clique over the same \((k-1)\)-witness, a proper divisor cannot approximate that gcd within budget. The required mean packet membership is then at least \(k(|P|-k)/(|P|-k+1)\), which is unbounded. Thus the witness count bypasses that **representation** obstruction rather than disproving it.

## Exact replay and archive lenses

- Single pool: \(P=(2,3,5,7,11)\), all 32 binary mark vectors \(a\), all \(X=1,\ldots,4620\), all \(1\le j\le k\le5\). With the prime and mark vectors encoded as bit masks, use \(T_K=m_K+((17K+11a)\bmod37)\). Count hits by accumulating indicators that some \(k\)-subset of the matching prime mask is active; check \(2310\,A(X)\binom{k}{j}\le X\sum_{|J|=j}2310/m_J\) by integers. All 2,217,600 tests pass.
- Two colours: \(P_1=(2,5,11),P_2=(3,7,13)\), mark masks \(0,1,11,24,63\) in the concatenated ordering, \(X=1,\ldots,2000\), all positive \(j_i\le k_i\le3\). Use \(T=m+((11a+13K_1+19K_2)\bmod37)\) with local subset masks. Multiply each inequality by the common product 30,030. All 360,000 tests pass.
- [March divisor/exponent census around 360](https://github.com/eliottcassidy2000/math/commit/2f00a40de4ca00cd5fd56fa906716ceb722fb497) keeps the divisor exponent pattern. The corresponding invariant here is a witnessed divisor of the *activated row*, not just a prime seen somewhere.
- [June sector-moment certificate, THM-534](https://github.com/eliottcassidy2000/math/commit/c53fa7b55ff09d8b193ff9a8b566ffc35f410f75) distinguishes the useful degree of a count from the full inclusion-exclusion table. Here the lower-order moment is already positive; there is no alternating cancellation to justify.
- [November marked residue selectors](https://github.com/eliottcassidy2000/math/commit/77569f0fdf73cd67537af8c812c72d020e300949) retain the mark through translation. Here a factor is not a witness by itself: its associated residue must be carried into every subset CRT test.
