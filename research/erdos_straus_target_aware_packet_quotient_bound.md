# Erdős–Straus packets need hit a target, not fill a residue sheet

The [three-copy packet test](https://github.com/eliottcassidy2000/math/commit/97e8d48c24cf61bab6af79319e3c5b3b3d201320) normally asks that an entire chosen parity layer fill its cyclic group. The [two denominator targets](https://github.com/eliottcassidy2000/math/blob/main/research/littlewood_erdos_straus_factor_graph_safe_prime_cayley_20261213.md), together with inversion, give an exact improvement in the size-only threshold. At a prime half-order the saving can be **two** relative to filling: a three-copy packet can prove that some denominator type works even if its size cannot certify either type separately.

## The target-set quotient rule

Fix a prime denominator p and proposed first denominator x, with prime residual q=4x−p=2L+1, L odd, and gcd(x,q)=gcd(x,p)=1. Enumerate the prime factor occurrences in x. Using each occurrence with exponent in {-1,0,1} gives the symmetric residue walk d/x for divisors d of x². In the cyclic coordinates \(\mathbb Z_2\times C_L\), it suffices to reach any of
\[
                   -1,\quad -p,\quad -p^{-1}\pmod q .
\]
The last two are reciprocal, so a symmetric walk reaches one exactly when it reaches the other. They count as two forbidden locations for a size bound even though they are the same success event. This distinction is different from a **single prime-factor sieve**, whose input set need not be invariant under inversion.

Partition the copies into disjoint packets, choose one parity per packet, and let \(B_i\) be the reachable second-coordinate set at that parity. Write \(S=\sum_i B_i\) for the resulting chosen layer, and \(T\) for all legal target coordinates in its parity. If \(T\) is nonempty, it suffices that for every nontrivial cyclic quotient of size \(h\mid L\),
\[
   c_h:=\sum_i (|B_i\bmod h|-1)\ \ge\ h-|T\bmod h|.
\]
The choices of packets and parities must be simultaneous. To prove the rule, if \(S\cap T\) is empty, let \(H\) be the stabilizer of \(S\); it must be proper since \(S\ne\varnothing\). In \(C_L/H\), the image of \(S\) is aperiodic and has size at least \(1+c_h\) by [Kneser's theorem](https://arxiv.org/abs/1303.3539). Because \(S\) is \(H\)-periodic, disjointness before projection forces disjointness there, hence size at most \(h-|T\bmod h|\), contradiction. If all the packets live in an affine coset \(b+J\) of a proper subgroup, one can first restrict \(T\) to that coset, subtract a packet basepoint from each \(B_i\), and run the identical test in \(J\) against the translated targets. An empty restricted target set gives no certificate.

For \(L\) prime and a nonzero coordinate \(t\) for \(-p\):
- If \(-p\) is even, its parity layer has \(T=\{t,-t\}\); score \(L-2\) suffices.
- If \(-p\) is odd, the odd layer has \(T=\{0,t,-t\}\); score \(L-3\) suffices. This can certify the union without certifying the \(-1\) target (score \(L-1\)) or the inverse pair alone (score \(L-2\)).
- For composite \(L\), distinct targets can collide in a proper quotient, so the saving must be recomputed there. The rule does not assert that any missing target is produced separately.

## Two strict finite witnesses

Take generator 5 modulo 23 and write a residue log as (parity, log mod 11).
* At \(p=2657,x=670=2\cdot5\cdot67\), the logs are \(2,1,13\). A width-three packet gives an odd set of size nine, score eight, against three targets \(\{0,2,9\}\) in the second coordinate. Width at most three cannot meet the odd full-sheet threshold ten or the threshold nine for the inverse pair alone: the best odd score over all partitions is eight. Verification reveals both types here, e.g. \(4/2657 = 1/670+1/79710+1/2670285\) using \(d=20\).
* At \(p=4817,x=1210=2\cdot5\cdot11^2\), the logs are \(2,1,9,9\). Width three attains even score nine, below full-sheet score ten, but \(\{3,8\}\) in the even layer suffices. With \(d=44\) the non-antipodal target gives \(4/4817=1/1210+1/253418+1/33569648915\).

A scan over thirteen prime half-orders and \(2\le x\le12000\), excluding copies already at \(-1\) and keeping no more than seven nontrivial copies, found 16 additional **rows** under the width-three cutoff (13 on the three-target odd comparison, three on the two-target even comparison). The comparator is the full-sheet size certificate at the same width, not exact target attainment or other row tests. The scan independently checked each hit with the complete signed walk. It does not prove a successful row for every prime.
