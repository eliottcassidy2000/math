# Sharp all-shift phase budget for equal dyadic valuations

This extends the [physical two-guard drop](https://github.com/eliottcassidy2000/math/blob/8c9ec13e210c02907e91684affc4d897dd8b6f41/research/lonely-runner-dyadic-actual-phase-two-guard-simultaneous-drop.md), keeping the same criterion at actual times, rather than an independently tunable phase for each speed.

Let N=2^h≥16 and fix 2≤j<h. Put L=2^(j−1). Among m guards all having valuation j, some odd phase r makes at least m−floor(m/L) guards safe for *all* N shifts at the times r/N²+k/N. This is the exact worst-case guarantee, for every m. More strongly, the least possible number of odd phases at which all m guards are safe is (N/2) max(0,1−m/L). Distinct speeds suffice for both sharp examples.

Proof: the source criterion says a guard 2^j u is not completely safe exactly when the centered residue of ur modulo N has absolute value <N/2^j. Odd u permutes the odd phases. The bad interval contains exactly N/2^j odd residues, a fraction 1/L. Averaging gives the first assertion; the union bound gives the second.

For sharpness take the odd parts from the L classes u_a=1+aN/L (a=0,…,L−1). For fixed odd r, the values u_a r run through an evenly spaced coset, spacing N/L, because multiplication by r permutes the indices a mod L. Exactly one lands in the open bad interval of length N/L: the endpoints are even and cannot be hit. Thus these L bad-phase sets partition the odd phases. For m≤L take different classes; for general m distribute multiplicities as evenly as possible. Adding multiples of N to the odd parts makes every speed distinct without changing any phase set.

In the source's notation, with nominal capacity B including all m marked guards, a sufficient anchored criterion is B−2^j(m−floor(m/L))<N. This compares physical grid certificates only and is not a converse for the existence of lonely times. In particular, up to three valuation-3 guards always switch off together on at least one quarter of the phases (for three), whereas four can prevent any simultaneous switch-off. On the last valuation layer j=h−1, the partition becomes one bad sign-pair per class, which is the same construction, not an asymptotic argument.

## Mixed boundary: valuations (2,3,3)

For N≥32, one guard of valuation 2 and two of valuation 3 always switch off together. The exception at N=16 is real: take odd parts (1,3,7). The first guard's safe sign-pairs are ±5 and ±7, blocked separately by 3 and 7 for valuation 3.

Proof after normalizing the first odd part to 1: its safe half S consists of centered magnitudes >N/4. Each valuation-3 bad set has size N/8, so to cover S the two must be disjoint and both wholly inside S. A valuation-3 bad set is bI, with b an inverse odd part and I the odd residues of centered magnitude <N/8. If bI⊂S, then because 1∈I, after changing sign we can write b=N/2−s with odd 1≤s<N/4. For odd x, bx≡N/2−sx mod N; hence sI must lie in the centered magnitudes <N/4. If s≥3 and N≥64, take the least positive odd x≥N/(4s). Then x<N/(4s)+2<N/8 and N/4≤sx<N/4+2s<3N/4, a contradiction. For N=32, s∈{3,5,7} is ruled out by x=3. Only s=1 remains, yielding a unique possible bI, since sign changes do not change I. Two such sets cannot cover S. This is a strict improvement over the phase-count bound, which is just zero for the mixed triple.

Direct residue replay: for N=16,32,64,128,256,512 the minimum number of odd phases safe for the mixed triple, with first odd part fixed at 1 and the other two arbitrary odd parts, is respectively 0,2,2,6,10,22. Each normalized sign-pair can be represented by one odd residue 1≤r<N/2; count twice for actual phases.

The arithmetic dictionary is a marked modular multiplication table: rows are odd phase r, columns are odd part u, and the bad cells are entries in a centered interval. The sharp equal-valuation bank is a subgroup coset in the column labels; a row permutes its evenly spaced entries. This transfers the multiplication-table structure, not merely the number of columns.
