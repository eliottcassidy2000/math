# Erdős 11: exact exceptional density and the 9–25–49 refinement

November 29, 2026. This supersedes the [overnight bound](../conjectures_io_overnight_index_20261129/README.md) and uses the [square-sum phase computation](../erdos_11_23_51_square_sum_25_32_20261129/README.md). No claim is made that the density vanishes.

**Literature correction.** [Sun and Zhao, Theorem 6.2](https://arxiv.org/html/2609.13894v1#S6) already prove, unconditionally, that almost every odd integer is representable if and only if no finite exponent cover exists, with one class modulo \(d_p=\operatorname{ord}_{p^2}(2)\) per distinct odd prime. The overnight reciprocal-Wieferich hypothesis is not needed for that equivalence. Here we identify the density in either case with the atom at zero of the previously constructed limiting law, bound its convergence, and sharpen the numerical upper bound.

## Exact density and the atom at zero

Fix \(B\), set \(W=\prod_{3\le p\le B}p\) over primes, and consider the odd residue cells modulo \(2W^2\). Let \(c_B\) be the fraction of cells where the tests at these primes already block all exponents. These cells contain only exceptions. In each other cell select one positive exponent \(e\le \operatorname{ord}_{W^2}(2)\le W^2\) surviving its small-prime tests (use \(e=1\) when \(W=1\)). For \(n>2^e\), a failure in that cell requires \(p^2\mid n-2^e\) for some \(B<p\le\sqrt X\) when \(n\le X\). CRT counts this for a fixed prime by \(X/(2W^2p^2)+O(1)\) in that cell. Summing gives
\[
c_B X/2-O(W^2)\ \le\ \#\{\text{odd failures}\le X\}\ \le\
(c_B+T_B)X/2+O(W^2\sqrt X+2^{W^2}),\qquad
T_B=\sum_{p>B}p^{-2}.
\]
The discarded small \(n\)'s cost at most \(2^{W^2}\) in total, not per cell. At fixed \(B\), then \(B\to\infty\), this proves that the density among odds exists and equals \(c_\infty=\lim_B c_B\), since the covering cells increase and \(T_B\to0\). It also shows \(0\le c_\infty-c_B\le T_B\). For a quantitative version, take \(B=(\log\log X)/8\). The prime number theorem gives \(\log W\le2B\) for large \(B\), so \(W^2\le\sqrt{\log X}\); also \(T_B=O(1/(B\log B))\) by partial summation. Thus the counting function equals \(c_\infty X/2+O(X/(\log\log X\log\log\log X))\), without assuming \(c_\infty=0\).

In the limiting-law model, take a uniform profinite exponent (Haar measure) and independent uniform target residues modulo \(p^2\). Let \(Z\) be the Haar fraction of exponent choices surviving every prime for the sampled target. Condition on the \(B\)-cell. Outside the complete-cover cells, the chosen exponent \(e\) furnishes a whole safe coset modulo the lcm of the small orders. On that coset, the expected lost proportion from the remaining primes is at most \(T_B\): at every exponent the target residue for \(p>B\) is independent and uniform, so hits with probability \(1/p^2\). If \(Z=0\) the entire coset must be lost up to Haar measure zero. This event has conditional probability at most \(T_B\) by Markov. Thus \(c_B\le\Pr(Z=0)\le c_B+T_B\), proving **\(c_\infty=\Pr(Z=0)\)**. In the probability model, almost every target with \(Z=0\) already has a finite exponent cover. A finite cover gives a positive-density CRT progression, so whether \(c_\infty=0\) reduces exactly to excluding all finite covers.

## Revised unconditional numerical bounds

The old proof charges at most \(0.376\) of the exponent space to the non-Wieferich primes and the two known Wieferich primes below the cutoffs. But the \(9,25,49\) calculation bounds those three non-Wieferich tests jointly by \(110/420\), not \(111/420\). Thus for \(Z\le\delta\) the rare active weights from primes above \(P\) need mass at least \(h=0.624+1/420-\delta\).

The order floor also improves. For the high Wieferich primes \(d=d_p=\operatorname{ord}_{p}(2)\), so \(p\equiv1\bmod d\) and \(p^2\mid\Phi_d(2)\): the prime divides \(2^d-1\) twice but divides none of the factors from proper divisors of \(d\). The replay computes cyclotomic values exactly, discards those \(\le P^2\), and strips explicit divisors below \(P\) or certifies Mersenne primality with Lucas–Lehmer. In the remaining quotient \(b\), a divisor \(p^2\) with \(p>P\) would have \(b=ap^2\), \(a<b/P^2\), \(a\equiv b\bmod d\). Test each remaining candidate cofactor by divisibility and integer square root. The resulting floors are \(d\ge101\) at \(P=4\cdot10^{12}\) and \(d\ge67\) at \(P=10^6\).

Use the previous prime-wheel mean bound and the distinct-prime product estimate, with \(M=1/101\) or \(1/67\) as the maximum single active weight. The exact replay gives:
  
| Wieferich data cutoff | Density of failures among odds | Upper density of fewer than \(0.01\log_2 n\) representations |
|---|---:|---:|
| \(4\cdot10^{12}\), published finite input | \(<10^{-816}\) | \(<10^{-803}\) |
| \(10^6\), small replay in the earlier note | \(<10^{-255}\) | \(<10^{-254}\) |

Both rows retain the [published Granville–Soundararajan](https://dms.umontreal.ca/~andrew/PDF/wieferich.pdf) reciprocal-order bound. The published-cutoff failure bound now uses a moment across 64 distinct large primes. These are density bounds, not a verification of every individual integer.

## Reduce the finite-cover search to a dependency core

Start with the prime factors of the moduli of the Wieferich classes in a proposed finite cover. Whenever an ordinary (non-Wieferich) bank prime \(p\) belongs to the current coordinate set, add the prime factors of \(\operatorname{ord}_p(2)\). Keep all Wieferich classes and only ordinary classes whose primes are reached. If the retained classes fail to cover, fix an avoiding assignment on the reached coordinates, up to all prime powers needed in the original lcm. For the remaining primes, assign coordinates in increasing order. Each discarded ordinary class has modulus \(p\operatorname{ord}_p(2)\), with all prime factors of \(\operatorname{ord}_p(2)\) strictly smaller than \(p\). Thus its still-free \(p\)-coordinate can avoid the one forbidden value, and later choices cannot reactivate that class. CRT finishes the extension. So discarding the unreachable classes preserves whether the bank covers.

The known Wieferich orders 364 and 1755 generate the coordinate primes \(2,3,5,7,13\); the ordinary orders at the odd ones are \(6,20,21,156\), adding no new coordinates. Even if every reachable ordinary class is used, the total reciprocal mass with both Wieferich ones is less than \(0.28\). Hence **any finite cover needs a Wieferich prime other than 1093 and 3511**. This rules out arbitrary augmentations of that known bank by ordinary primes; it does not exclude banks containing unknown Wieferich primes.

Replay with **node replay.js**. This verifies the order floors, exact decimal inequalities, and small-bank orders; it does not duplicate the published full cutoff computation.
