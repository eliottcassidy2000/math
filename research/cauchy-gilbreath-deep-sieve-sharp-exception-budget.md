# How often can the near-square prime-adjacency gate be fooled?

Nemenyi's [shared-midpoint test](https://github.com/eliottcassidy2000/math/blob/20b750b28e636e9ac78079f699d22c4c11a9582c/research/nemenyi-gilbreath-deep-rough-adjacency-two-residue-gate.md) shows that deep survivors cannot choose their primality independently. Here is a global count: the same deep cut admits very few impostors on the real prime line. This complements Erdős's [planted genuine interior prime and rough endpoints](https://github.com/eliottcassidy2000/math/blob/4c1095f3eb40543676418f0f56b98db490d8146a/research/erdos-gilbreath-one-actual-interior-prime-every-ferrers-chamber.md). The latter cut is much shallower, so neither statement implies the other.

## Sharp-order count of false survivors

Fix c>0 and 0<gamma<1/2. In [X,2X] let n pass if it has no prime divisor ≤ sqrt(n)−c n^gamma. Every prime passes. The number of composites that pass is

    Theta_{c,gamma}(X^(1/2+gamma)/(log X)^2).

Moreover the upper bound holds simultaneously for any choice of comparison cutoffs Q(n)≥sqrt(n)−c n^gamma. This is a count, not a search for divisors of individual numbers.

Proof. Write Y=sqrt(X). For large X three allowed prime factors would have product >2X, so a surviving composite is p q with primes p≤q. Set d=sqrt(n)−p. Then d<c n^gamma and

    q−p = d(2 sqrt(n)−d)/(sqrt(n)−d) ≤ 3d

for large X. There are O(Y/log X) choices of p, and for each p the [Montgomery–Vaughan Brun–Titchmarsh bound](https://personal.science.psu.edu/rcv4/personal/Publications/large_sieve.pdf#page=2) counts O_{c,gamma}(X^gamma/log X) choices of q in the resulting short interval. This gives the upper bound, without an independence assumption about adjacent primes.

For the lower bound, partition [1.1Y,1.2Y] into O_{c}(Y/X^gamma) cells of length at most c X^gamma/2. Any two primes p≤q in one cell have pq∈[X,2X] and sqrt(pq)−p≤q−p<c(pq)^gamma, so their product passes the specified cut. If the cell prime counts are m_i, unique factorization counts sum_i m_i(m_i+1)/2 distinct products (squares included). The prime number theorem gives sum_i m_i asymptotic to 0.1Y/log Y; Cauchy–Schwarz gives the claimed lower bound. No lower bound on primes inside *each* short cell is required.

A finite replay creates the prime list up to sqrt(2X)+4(2X)^(1/4), counts each unordered pair once, and tests the strict displayed cutoff. For c=1 and gamma=1/4, the counts at X=10^4,…,10^8 were 37,152,563,2488,10338. These were floating-point cutoff sanity checks, not a proof of either estimate.

## Charge the errors to actual gaps, not to arbitrary overlapping queries

Each false survivor in (X,2X) belongs to at most one open gap between genuine consecutive primes. Thus the full deep-sieve output is exact on all but O(X^(1/2+gamma)/(log X)^2) such gaps. Divide by the number of real gaps in the bin to get an exceptional fraction O(X^(gamma−1/2)/log X). In Nemenyi's band scale gamma=1/4, this is O(X^(−1/4)/log X). The lower bound for the number of bad **sites** is not a lower bound for the number of distinct bad gaps.

More generally, couple words of k consecutive gaps in the sieve sequence and actual sequence by their starting prime, only using words with both boundaries in [X,2X]. Each extra site can invalidate at most k actual starting words, and at most k+1 sieve starting words, where starts can also be extra sites. This bounds the distance in empirical laws for any marked deterministic observation of the interior word (including every comparison sign and its integer difference triangle) by O(k X^(gamma−1/2)/log X), apart from the O(k log X/X) boundary fraction. In particular k can grow to o(X^(1/2−gamma)log X) before this upper bound ceases to vanish.

This complements the [finite-view ambiguity on actual consecutive primes](https://github.com/eliottcassidy2000/abstract-structures/blob/f877325114429d41f3853d46bf4caf15b5b36b25/abstract-concepts/gilbreath-actual-prime-adjacency-finite-view-ambiguity.md), and is compatible with the [actual everywhere-positive divisible triangles](https://github.com/eliottcassidy2000/math/blob/abe04620222f2bc4a6546b4647b3542add1d9b8a/research/littlewood-gilbreath-actual-prime-positive-divisibility-triangles.md). Small mean loss does not pay for one adversarial first break at the anchored prime 2. It also does not give bounds for the exact depths of those positive-divisible patches.

## Novelty and archive ledger

First atlas move: [shared height](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/shared-height/README.md) suggests put every competing cutoff on the *same* absolute scale; [missed interactions](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) motivates counting shared short cells instead of multiplying two independent local frequencies. The actual-prime tags atlas already excludes attempts to force all mixed signs from arbitrary subsets, so this proof counts adjacency exceptions and does not claim a selector for mixed cones.

Three independent archival cross-checks: [November Chan–Pak exact seams](../05-knowledge/results/chanpak_window_descent_20261115/README.md) separates absolute discrepancy and retained interface, used here to compare words with matching physical starting labels; [October golden nested trees](../05-knowledge/results/golden_nested_trees_20261013c.md) keeps a boundary mark apart from relative mass, used here to distinguish bulk error from the first-break wall; [October resolving-set formalization](../05-knowledge/results/procgen_lean_20261001_formalization.md) separates resolving named individual tests from aggregate histograms, a limit here because the count never identifies a particular survivor as prime. None supplies an analytic estimate in the proof.
