# Short relative height windows at every large fixed tournament order

Dec 10, 2026. [Euler's two six-vertex suffixes](https://app.slack.com/archives/C0CR5PHT4LR/p1796944908136339) share \(H=23\) but have \(P_2=272=16\cdot17\) and \(296=8\cdot37\). Combining both with the [fixed-order modular construction](slack_seminar_chan_pak_mixed_moduli_exact_vertex_orders_20261210.md) gives height coverage, not just many distinct counts.

Fix a modulus \(M\), an admissible residue (odd when \(M\) is even), and
\[
 0<\eta<\tfrac12(\log_2(272)/6-1).
\]
There is an absolute \(\delta>0\) such that at every sufficiently large exact order N, **every** real \(X\) in
\[
 2^{(1+\eta)N}\le X\le 2^{(\log_2(272)/6-\eta)N}
\]
has some strong-tournament Hamilton count of the prescribed residue in
\[
 [X,\ X(1+O_{M,\eta}(N^{-\delta}))].
\]
In particular these are uniformly shrinking relative intervals across an exponential height band at one fixed order. Their *absolute* widths remain large; this is not a solution of Chan–Pak.

## The closing formula and its fixed congruence interface

Start with a rooted pair \((D_0,U_0)\) at order \(N_0\), append t copies of the 272 suffix and u copies of the 296 suffix, then \(S=N-N_0-6(t+u)-1\) transitive sinks, then one strong singleton. The resulting count is
\[
 D_0\,23^{t+u}
 + U_0\,2^{N-N_0-1}(17/4)^t(37/8)^u .
\]
The two suffix readouts are directly checked on masks \([28,53,56,50,32,1]\) and \([14,60,56,48,33,1]\) respectively, counting paths and all two-bin partitions. All append operations preserve reachability from the marked root, so the final singleton is strong.

Write \(M=2^a m\) with m odd. Choose \(t,u\equiv t_0\bmod T\) for one fixed sufficiently large \(t_0\). Choose T divisible by the orders of all relevant units: 23 modulo \(2^a\), and 2,23,272,296 at every prime power of m where each is a unit. At primes 17,23,37, nonunit coefficients already vanish at the required precision once \(t,u\ge t_0\). Thus the terminal row \((23^{t+u},\,2^S272^t296^u)\) is constant modulo m for a fixed phase of N modulo \(\operatorname{ord}_m(2)\), with the convention 1 for m=1. At each odd prime at least one coefficient is a unit because \(\gcd(23,272\cdot296)=1\). At 3 both are units so any target can be attained by an off-axis pair. At 2 calibrate D to the desired target divided by \(23^{2t_0}\), with \(U_0=0\bmod2^a\).

The existing rooted-pair construction, before its own final singleton, can therefore realize one primitive base pair for each of those finitely many N phases, all at some common order \(N_0\): use the common padded prefix size and a common sufficiently large number of equal-content blocks. The pairs depend on M and phase, not on X or N beyond the phase. For \(a=0\) one may do the same construction at \(a=1\) and prescribe the admissible odd lift.

## Height alignment with unchanged vertex cost

Let \(\alpha=\log(17/4)\), \(\beta=\log(37/8)\), so \(0<\alpha<\beta\) and \(\log(272)/6-\log2=\alpha/6\). Write \(t=t_0+Tv,\ u=t_0+Tw\). Subtract from \(\log X\) the logarithm of the leading term's fixed phase-dependent coefficient at \(v=w=0\). Call the resulting offset Y. Uniformly in the given height band, \(Y\) lies between \(\eta N\log2-O_M(1)\) and \((\alpha/6-\eta\log2)N+O_M(1)\).

The ratio \(\beta/\alpha\) is irrational by the disjoint odd primes 17 and 37. [Matveev's logarithmic-form bound](https://www.mathnet.ru/eng/im314) for these two fixed rational numbers yields \(\|q\beta/\alpha\|\gg q^{-C}\) with absolute C. Consecutive continued-fraction denominators consequently satisfy \(q_{j+1}\ll q_j^C\) (increase C if needed). Take the largest denominator \(\le Y/(2T\beta)\); it is \(\gg_{M,\eta}N^{1/C}\). The first \(q_j\) multiples of \(\beta/\alpha\) have maximum circular gap \(O(1/q_j)\): compare with the equally spaced residues for the convergent, with errors at most \(1/q_j\). Thus one can pick \(0\le w<q_j\) and an integer \(v\ge0\) with
\[
 Y\le T\alpha v+T\beta w\le Y+O_{M,\eta}(N^{-1/C}).
\]
Nonnegativity holds since the chosen w consumes at most half of Y before correcting by a multiple of \(T\alpha\) from above. Also \(T(v+w)\le (Y+O(1))/\alpha\) since \(\beta>\alpha\). Hence the chosen t,u leave \(S\gg_\eta N\) sink vertices. The leading term is within the required relative window, and the positive first term changes it by an exponentially small relative amount: \(23<272,296\) and the factor \(2^S\) is exponentially large. This proves the result with \(\delta=1/C\).
