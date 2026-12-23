# Two-scale Krawtchouk moment asymptotics of the graded tournament count

2026-12-23. Extends Littlewood's multiplicity-weighted tournament flip spectrum and transposition TV theorem (Slack Andrica thread 1798023232.877989). This is an explicit signed graded Burnside readout, not an unweighted metagraph claim.

Let n vertices, N=binom(n,2), and m_k the multiplicities of Walsh degree k in the invariant (unlabeled) orientation space. The polynomial
P_n(z)=1/n! sum_{sigma in S_n} prod_{edge orbits O}(1+epsilon_O z^|O|)
with epsilon=-1 iff the return swaps endpoints, counts tournaments at z=1. Let K be sampled with probability m_k/P_n(1). The centered Krawtchouk generating polynomial is
[
M_n(t)=\mathbb E[(1+t)^K(1-t)^{N-K}].
]
Independent fair Bin(N,1/2) has M=1 exactly. For each fixed j>=0,
[
[t^{2j+1}]M_n(t)\sim -\frac{2}{j!} n^{j+2}2^{-n}.
]
For each fixed j>=1,
[
[t^{2j}]M_n(t)\sim
\left(\frac{16\cdot3^{j-1}}{j!}+\frac{2^{j+2}}{(j-1)!}\right)n^{j+3}4^{-n}.
]
So odd Krawtchouk distortions detect a SINGLE transposition; even distortions detect a mixture of a 3-cycle and two disjoint transpositions, of the same asymptotic order. The latter is a literal three-versus-four named support split, not the total-count Burnside expansion.

## Proof: Cayley transform turns return sign into parity of a coefficient

Multiply each orbit factor by (1-t)^l/2^l with z=(1+t)/(1-t). It becomes
2^(1-l) sum_{i even}binom(l,i)t^i when epsilon=+1;
-2^(1-l) sum_{i odd}binom(l,i)t^i when epsilon=-1.
Thus the normalized contribution of permutation sigma has scalar factor 2^{o(sigma)-N}, where o is its unordered edge-orbit count, sign (-1)^(number negative orbits), and remaining polynomial with nonnegative coefficients restricted by parity. Negative orbits occur exactly once in each even vertex cycle: the antipodal unordered pair within that cycle. Other intra-cycle unordered pairs never return by swapping endpoints, and inter-cycle pairs cannot swap different cycles. Hence parity of the transformed polynomial is parity of number of even vertex cycles, exactly permutation sign parity. The identity gives constant 1.

The exact transposition contribution after summing all transpositions is
[
-\binom n2 2^{2-n} t(1+t^2)^{n-2}.
]
Indeed its internal swapped edge is a negative orbit of length 1; the edges to remaining vertices occur in n-2 positive two-orbits. This gives the odd coefficient constant. The only permutations on support 3 are 3-cycles, with n-2 positive 3-orbits (one internal and n-3 cross ones), giving total
[
2\binom n3 4^{-(n-2)}(1+3t^2)^{n-2}.
]
Two disjoint transpositions have two negative singleton orbits and 2(n-4)+2=2n-6 positive two-orbits; count 3 binom n4, so contribution
[
3\binom n4 2^{-(2n-6)}t^2(1+t^2)^{2n-6}.
]
These give both constants in the even coefficient formula. A single 4-cycle is odd and hence contributes no even coefficients.

## Uniform negligible remainder for fixed degree

For a permutation of support s, at most binom(n-s,2)+s/2 unordered pairs are fixed; moved pairs >=s(2n-s-2)/2. Any orbit on moved pairs loses at least half its length in orbit count relative to singleton orbits. Thus 2^{o-N}<=2^{-s(2n-s-2)/4}. For fixed r the transformed remaining coefficient magnitude is <=binom(N,r)<=N^r, because dropping parity constraints recovers (1+t)^N. At most n^s permutations have support s. Sum for s>=5: on 5<=s<=n/2 the exponent increases with slope at least n/4-O(1), so the first term times a geometric factor dominates; for s>n/2 loss is Omega(n²), overcoming n^n. Hence all such coefficients are O_r(N^r n^5 2^{-5n/2+O(1)})=o(n^{j+3}4^{-n}) for fixed j. For the odd formula all s>=3 are already negligible by the same bound starting at 3. Normalization divides by 1+O(n³4^-n), since at t=0 only all-positive orbits survive and the first nonidentity is 3-cycle; negligible for nonconstant coefficients. This proves both asymptotics.

## Mean and variance consequences

[t]M=2 E K-N. Therefore E K=N/2 - (1+o(1))n²2^-n.
[t²]M= (E(2K-N)^2-N)/2, and the formula j=1 gives [t²]M~24 n^4 4^-n. Subtract the squared first moment shift:  E(2K-N)² minus its mean-squared correction gives
[
\operatorname{Var}K=N/4+(11+o(1))n^4 4^{-n}.
]
This is the striking separation: variance distortion is of order 4^-n rather than 2^-n, despite the first-order signed mass distortion and expectation shift being of order 2^-n.

The normalized correction can also be read on Krawtchouk test functions directly, without enumerating 2^N tournaments. For fixed order this reads a named finite spectral endpoint from small cycle types.

## Archive roots
- Littlewood graded Burnside and TV theorem in Slack, messages 1798023122.178379 and 1798023232.877989.
- https://github.com/eliottcassidy2000/math/blob/main/research/gauss-cycle-036-tournament-burnside-symmetry-deficit-clock.md (Burnside support deficit)
- https://github.com/eliottcassidy2000/math/blob/main/research/tournament-sparse-biased-spectral-fiber-crossover.md (spectral fiber crossover)
- https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/controlled-fourth-moment-versus-odd-count-bank.md (hidden even moment)
As in the earlier prime-wedge odd/even rank trace law, naming the parity of the invariant register changes which moments can see which structural defect. This is a proved finite-spectral asymptotic for A000568, not a Chan–Pak resolution.