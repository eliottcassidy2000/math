# Erdős #25: charge long cofactors and late primes to different ledgers

December 10, 2026. This strengthens [Gauss's moving prime-transversal theorem](gauss_erdos25_moving_prime_transversal_density_20261210.md). We retain its chart argument but change the estimate for late full moduli. This is a restricted theorem, not the unrestricted conjecture.

Take distinct moduli with arbitrary single residues, activated only beyond the modulus. At each cutoff \(X\), assign a prime divisor \(p_i\) to each \(n_i\le X\), and write \(n_i=p_ir_i\). Put
\[
L=\log X,\quad \ell=\log L,\quad
A_X=\sum_p m_p/p,\qquad m_p=\#\{i:p_i=p,\ n_i\le X\}.
\]
**Theorem.** If assignments exist with \(A_X=o(L/\ell)\), the activated union has natural density equal to the unactivated Haar mass. In particular a common per-prime capacity \(M_X=o(L/\ell^2)\) suffices, improving the previous \(o(\sqrt{L/\ell})\) sufficient capacity. The assignments may change at every cutoff.

### The complementary estimates

Use \(W=\lceil\sqrt{(A_X+1)L/\ell}\rceil\). Gauss's first truncation discards \(r_i>W\) with reciprocal loss at most \(A_X/W\). Set \(Q=\operatorname{lcm}(1,\dots,W)\prod_{p\le W}p\), with \(\log Q=O(W)\). Define \(R=\log Q+2\log L\) and \(N=Xe^{-2R}\). The point is to discard late rules by summing **over cofactors**, not by applying the worst load of a prime:
\[
\sum_{\substack{N<n_i\le X\\r_i\le W}}\frac1{n_i}
\ \le\ \sum_{r\le W}\frac1r\sum_{N/r<p\le X/r}\frac1p
\ \ll\ \frac{(1+R)\log(2W)}{L}.
\]
Every pair \((p,r)\) can appear at most once because the full moduli are distinct. The uniform inner bound follows from dyadic intervals and Chebyshev above \(N/W=X^{1-o(1)}\). In particular this estimate is completely independent of the assigned prime loads. Both losses are \(O(\sqrt{(A_X+1)\ell/L})=o(1)\). Activation bounds the count of discarded hits by \(X\) times the reciprocal loss.

For completeness, \(r_i\le W\) implies the cofactor divides \(Q\). If \(p_i\le W\) the entire modulus divides \(Q\), including one extra occurrence of \(p_i\). Otherwise \(p_i\) is coprime to \(Q\). Thus on every \(Q\)-chart the surviving cylinders are whole, empty, or single prime residue classes with modulus \(\le N=o(X/Q)\). As in Gauss, first-owner weighting gives an upper bound \(2+o(1)\) times chart Haar mass: distinct classes at the same prime are disjoint, distinct prime coordinates are independent, and a class's count is at most its interval length divided by the prime, plus one. Every fixed finite prefix period divides \(Q\) eventually. Count its charts exactly and use the constant upper bound only on the complement, then send the prefix to infinity. This proves natural density. Finally \(A_X\le M_X\sum_{p\le X}p^{-1}=O(M_X\ell)\) gives the capacity claim.

### Strictness even for divergent reciprocal families

For each sufficiently large prime \(j\) in a very sparse increasing sequence, set \(a=\lfloor j/2\rfloor\) and
\[
C_j=\binom ja/j,\qquad L_j=C_j^{4/3},\qquad Y_j=\exp(L_j/a).
\]
Choose \(j\) new primes between \(Y_j\) and \(2^jY_j\) by successive Bertrand intervals. Include as moduli every product of an \(a\)-subset of those primes. All the logarithms of the moduli lie between \(L_j\) and \(L_j+aj\log 2\); choose the stages with disjoint prime banks and modulus ranges. These products admit a fixed representative assignment of load \(C_j\) on each prime: cyclic rotation acts freely on the \(a\)-subsets because \(j\) is prime, so select one element on an orbit representative and rotate it around. At any cutoff within or after this stage the maximal load from it is at most \(C_j=L_j^{3/4}\). Add all plain prime moduli outside the reserved banks and assign each to itself; their reciprocals diverge since the reserved primes have summable reciprocals.

These loads satisfy the new common-capacity bound at all sufficiently large cutoffs. At the end of stage \(j\), however, every assignment must place \(j C_j\) moduli among just \(j\) primes, so its maximum load is at least \(C_j\). With \(\log X\sim L_j\), that is well above the previous \(o(\sqrt{\log X/\log\log X})\) bound. This separates the hypotheses; it is not a claim that the earlier theorem or another theorem could not prove density for this family by first removing a summable subfamily.
