# Read a sheet bank from a truncated star curve without taking second differences

The [controlled-center inverse](https://github.com/eliottcassidy2000/math/blob/c031c4fdc3facebec77063e714bfa7f506daf492/research/mixed_prime_odd_bank_second_prime_center_witness_20261214.md) uses second differences of the whole curve. A truncated curve through integer center K already gives a sharp prefix and admits a binary-search decoder that works with bounded noise. This is the positive singleton-star curve, **not** the histogram of all discrepancies.

Let t be the known bank size, S its prime sum, and p_1<…<p_t its sheet primes. The cost at center c is
```
C(c)=S+c−2^(1−t) Σ_h m_h min(c,h).
```
The positive heights h are the sums of nonempty subsets of the first t−1 primes. A subset with largest index i contributes with multiplicity t−i: any later prime can be the deleted maximum. Read C(0)=S.

Suppose the first j−1 primes have already been recovered, with j<t. Compute the histogram contributions whose subsets use just those known primes, with those same multiplicities; call their loss L_known(c) and their total multiplicity D_known. The full number of positive-height subsets, with multiplicities, is 2^t−t−1. Thus D=2^t−t−1−D_known is known without knowing a remaining prime. The computable extrapolated line is
```
P(c)=S+c−2^(1−t)(L_known(c)+Dc).
```
The difference C(c)−P(c) is 2^(1−t) times the sum of (c−h)_+ over unresolved heights. Those heights are all at least p_j, and the singleton p_j occurs exactly t−j times among them. Therefore for integer centers the difference is exactly zero for c≤p_j and at least (t−j)/2^(t−1) for c>p_j. The first nonzero comparison is c=p_j+1. It can be found by binary search, not by reading every center. If the comparison at K is zero, then no more prime at most K−1 is hidden; if all but one prime are recovered, get the last one by subtraction from S, regardless of K.

The comparison remains correct under arbitrary absolute cost error strictly less than (t−j)/2^t: threshold the single measured value minus P(c) at (t−j)/2^t. At c=0 round to recover the exact integer S (the assumed error is below 1/2). Exact recovery of previous primes keeps the extrapolated line noise-free. Thus to recover the first k primes observed by the cutoff, the uniform error bound (t−k)/2^t suffices, with logarithmically many queries per prime plus a cutoff check. To certify that no further prime is in range, apply the corresponding j=k+1 tolerance to the last check. No claim is made that this noise tolerance is the minimax threshold for the full curve.

**Sharp two-bank cutoff.** For two same-rank banks with equal S, let i be the first differing index and r the smaller prime there. Necessarily i<t. Their controlled curves agree at all integer c≤r. At c=r+1 the bank containing r is exactly (t−i)/2^(t−1) more expensive. This is an exact first-cut separation, not just a lattice bound: the cost difference comes from precisely the t−i singleton copies, with all previous subsets canceling. For {2,3,5,13} and {2,3,7,11}, both sums are 23 and the first distinction is at center 6, by 1/8. The [unrestricted cost-histogram inverse](https://github.com/eliottcassidy2000/abstract-structures/blob/93b82775eef11552842753c363161bbe2c0cdfae/abstract-concepts/mixed-prime-sheet-bank-inverse-spectrum-cutoff.md) distinguishes those same banks at normalized cost 15/2, a different read and scale.

Archive transfer: [adaptive pivot charging](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/adaptive-pivot-charging) suggests spending a probe only on a proven decision threshold; [fixed-short ledger](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/fixed-fiber-ledger) suggests subtracting the known fiber with its full multiplicity; [exact versus noisy trace](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) motivates the strict half-gap bound on actual scalar reads. The content here is for cycle trades and makes no unrestricted Erdős claim.
