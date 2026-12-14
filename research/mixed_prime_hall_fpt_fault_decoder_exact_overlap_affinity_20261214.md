# Fault-tolerant mixed-prime reads: FPT decoding and pairwise overlap

At the [sharp adversarial threshold](https://github.com/eliottcassidy2000/math/blob/0a37dd1e33e45df2e1020be9f1838c11d0c41764/research/mixed_prime_frobenius_adversarial_read_distance_20261214.md), the decoder can be made **fixed-parameter in the number e of unflagged errors**, rather than enumerating t^e possibilities. The same recurrence also gives the exact pair-specific overlap, not just the worst-case distance.

## Keep a small high-sheet core before enumerating errors

Drop the flagged erasures. Order the remaining t' sheet primes increasingly. Among suffixes of this list keep the shortest with size r>2e for which
```
d < 2^(r−2e−1) times the product of the smallest r−2e primes of the suffix.
```
There is such a suffix whenever the retained list meets the sharp worst-case condition, and selecting it does not depend on any histogram values. Now enumerate possible bad subsets of the suffix only and apply the [peeling decoder](https://github.com/eliottcassidy2000/math/blob/62965f5774b27b44ecda7974676118e5f0a4aa57/research/hall_mixed_prime_arithmetic_auxiliary_lifts_and_exact_peeling_20261214.md) to the other coordinates; verify the candidate against all observations. The promised error bound continues to hold in the suffix, whose threshold ensures uniqueness.

Define s_d to be the least s for which 2^(s−1) times the product of the first s ordinary primes exceeds d. If t'≥2e+s_d the largest 2e+s_d retained primes already pass the suffix test, by comparison with the first s_d primes. If t' is smaller then r≤t'<2e+s_d anyway. Thus the enumeration costs at most
```
2^r ≤ 4^e · 2^s_d = 4^e · d^o(1).
```
Here s_d is asymptotic to log d/log log d; even the elementary bound s_d≤ceil(log_2(d+1)) follows from the threshold and gives a fixed polynomial factor. All other work is polynomial in the observed data and d, so the process is FPT in e, with no extra parameter for the number of erasures. Selecting large primes is only for the decoder's core, not a change to the sharp worst-case threshold of the full given list.

## The actual common histograms of a pair

Fix two base counts m_j,m'_j and one sheet prime p. Define a signed sequence recursively along each p-chain:
```
D_j = m_j−m'_j + D_(j/p)/p,     with nonexistent indices zero.
```
If b_j and b'_j are the numbers of nonidentity returns for the two inputs, equality of their read histograms forces b_j−b'_j=D_j. Therefore the complete common-read fiber is the product of the intervals
```
max(0,D_j) ≤ b_j ≤ min(m_j,m'_j+D_j),
```
with D_j integral and the tail beyond d checked (both return counts must vanish there). These inequalities are sufficient independently on each site: choose b'_j=b_j−D_j, and the histogram formula agrees term by term. Each return count vector determines its histogram injectively for a fixed top type, by the same recurrence. Hence the exact overlap cardinality is the product of the integer interval sizes. In particular equality of line masses is only the first obstruction; the signed prefix differences must be divisible and fit within actual cycle budgets.

There is also an exact statistical counterpart. For uniform prime-sheet translations b_j is binomial with m_j trials and parameter 1−1/p, independently across j. Write P_j(z),Q_j(z) for these binomial masses under the two types. The Hellinger affinity of the two unmarked histogram laws is exactly
```
product_j sum_(b in the interval above) sqrt(P_j(b) Q_j(b−D_j)).
```
This follows by summing over common histograms using the injective b label and then taking the product over independent sites. An impossible interval makes the affinity zero. This determines pair-specific distinguishability, whereas the fault threshold is a minimax support-distance result. Neither assertion treats unconditioned primes as independent or identifies finer classes than the base cycle type.
