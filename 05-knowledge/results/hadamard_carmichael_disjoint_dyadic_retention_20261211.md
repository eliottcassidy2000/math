# Dyadic inverse-totient retention on all two-prime odd supports

December 11, 2026. Let \(A(m)=|\varphi^{-1}(m)|\) and \(j\) be the length of the initially absent prefix of \(5,17,257,65537\) from the odd part \(D\). For every odd \(D\) with at most two distinct prime factors and every \(k,h\ge0\),
\[
 A(2^{k+h}D)\ \ge\ \left\lceil c_j A(2^kD)\right\rceil,\quad
 (c_0,c_1,c_2,c_3,c_4)=(2/3,4/5,8/9,16/17,32/33).
\]
There is no bound on the two prime powers. More generally the same result holds for all but a set of relative density less than \(22\cdot10^{-6}\) among odd parts, with the exceptions in this statement meaning *not covered by these certificates*, not actual failures of the inequality.

## Three terminals can replace the four-terminal bank

Use the [six-absorber normalization](carmichael_dyadic_totient_retention_releases_all_old_carriers_20261211.md), with absorbers \(3,7,43,1033,13,19\) in that order. The new three-omission banks are
\[
           \{A,B,127\},\qquad A\in\{79,157\},\quad B\in\{6199,24793\}.
\]
The first two terminals have the same odd debits within each pair of choices, but different grades: \(79-1=2(3\cdot13)\), \(157-1=4(3\cdot13)\), \(6199-1=2(3\cdot1033)\), and \(24793-1=8(3\cdot1033)\). The important substitution is \(127-1=2(3^2\cdot7)\): it changes the debits, unlike the swaps of grade within the first two slots, and dispenses with both older terminals into 19. It is not a certificate when 127 itself is allowed indiscriminately; choose the bank from the actual support.

For each bank the code checks every saturated odd residual, and all 16 free Fermat masks. Each feasible absorber/terminal subset of grade \(g\) contributes once to the odd-root profile \(a_g\). A residual coordinate beyond the total possible debit has constant forced-selection status; that is why the enumeration is exhaustive at unbounded valuations. The full inverse-totient count in that fixed external base is \(a_g+\sum_{i\le g}a_i\). Comparing this with its earlier running maximum verifies every dyadic shift. If some simple Fermat switches are fixed by the external base, the actual initial free prefix is at least \(j\) and \(c_j\) is nondecreasing, so summing over the disjoint bases preserves the desired bound.

## Select a disjoint bank before reading the grades

The old six-absorber bank \(\{79,6199,4903,457\}\), the new bank \(\{157,24793,127\}\), and the smaller-absorber bank \(\{13,19,37\}\) from the [15-bank classification](https://app.slack.com/archives/C0CR5PHT4LR/p1796955744391969) are pairwise disjoint. An odd support with at most two primes cannot intersect all three. This proves the unconditional two-prime-support theorem with no search of actual totient preimages.

For the density statement recheck all 15 small-absorber banks, all four new banks and the old four-omission bank. The [standalone replay](../../04-computation/hadamard_carmichael_disjoint_dyadic_retention_20261211.js) independently checks each. A support pattern is undecided only if it intersects every bank. If \(P\) is the finite union of all test primes, CRT gives exact relative density
\[
 \frac{\displaystyle\sum_{J\subseteq P:\ J\text{ hits every bank}}
                  \prod_{p\in P\setminus J}(p-1)}
      {\displaystyle\prod_{p\in P}p}
 < 22/10^6.
\]
The computation uses integers only. On three-prime support the only unresolved patterns are \(\{13,79,157\}\), \(\{13,6199,24793\}\), and the eight sets \(\{u,127,v\}\) with \(u\in\{13,19\}\) and \(v\in\{79,457,4903,6199\}\). This is the residual support problem for this list of certificates, not a necessary obstruction in the full inverse-totient problem.
