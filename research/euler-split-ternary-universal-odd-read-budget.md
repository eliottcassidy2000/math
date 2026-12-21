# Finite odd Sylow probes: optimal worst-case integer budget and quantifier distinction

In the [equal-time detector bank](hadamard-split-ternary-optimal-odd-sylow-detector-bank.md), every index n≥4 corresponds to a pair whose odd terminal-order ratio is 2^n−1. A probe at odd Sylow prime ℓ detects the pair exactly when ord_ℓ(2)|n. Two natural orderings of the quantifiers give different answers.

**Universal probe bank.** For N≥9 the fewest probes detecting all indices 4≤n≤N is π(N), by the independent tests at 4,9 and every prime q≥5. Replacing the order-4 and order-9 probes by orders 2 and 3 can only increase coverage. More strongly the smallest possible *largest probe prime* of any such bank is
```
max_(prime q≤N) P⁻(2^q−1),
```
where P⁻ means least prime divisor. For q≥5, the test at index q forces an order-q probe; it has least possible choice P⁻(2^q−1). At q=2, the compulsory index 4 can be read by 3, the smallest admissible odd prime. At q=3 the compulsory index 9 can be read by 7; a smaller odd prime has order 2 or 4 and cannot detect it. Taking these least divisors attains the bound simultaneously. For 4≤N≤8 omit q=3 from the maximum. Neither a larger bank nor a composite-order probe can improve the largest-prime cost.

**One pair known in advance.** The least single prime able to detect it is P⁻(2^n−1). If only its stopping time is known, use the two heights in that time fiber to determine n first. This is an existence and optimality statement; it does not promise that finding the least prime is efficient. No cryptographic algorithm is involved in the order calculation.

The universal-bank cost is discontinuous only at the newly forced prime indices (and the early compulsory order-3 index 9). In contrast the density-optimal bank with a fixed number of reads is ordered by *doubling orders*, not by the magnitude of the Sylow probes. These are distinct optimization problems on the same terminal certificates. This is a quantitative version of the earlier distinction between a marked instance check and a global bank with no input-specific selection.
