# Any finite integer difference triangle lifts to a prime subsequence, up to an odd scale

Let h_0,...,h_(n−2) be an arbitrary finite integer row, and let A be the product of the odd primes ≤n. There are infinitely many increasing n-term prime subsequences P_0,...,P_(n−1) whose normalized half-gap row is
```
(P_(i+1)−P_i)/2 = G + A h_i
```
for some positive baseline G. Thus the entire absolute-difference triangle of the h row, including all signed subtraction decisions, zeros and 2-adic valuations, appears on actual primes: every value is multiplied by the same **odd** A. Prescribed fixed composite buffers around the marked primes are allowed. This generalizes the [positive four-site prime-subsequence construction](https://github.com/eliottcassidy2000/math/blob/a6cda6c6021e29a78ca10c60b18ab3aeef8e9635/research/gilbreath-four-site-positive-tapes-on-actual-prime-subsequences.md), but does not imply the marked primes are consecutive.

If the original integer tape of partial sums already passes the relevant local tests, the scale A can be omitted as specified below. In particular the [periodic no-zero lift](https://github.com/eliottcassidy2000/math/blob/4cd4cdcb59bea3101e326702fdab6cb0250b27a8/research/gilbreath-periodic-lift-two-cuts-exponential.md) has unconditional prime-subsequence realizations with all its deeper differences **unchanged**; increasing the common half-gap baseline only changes the top row.

## The affine drift does not enter the deeper triangle

Put H_i=Σ_(j<i)h_j. The marked values are affine-linear forms
```
P_i(t,G)=t+2 i G+2 A H_i.
```
Take t odd and G divisible by A. At odd ℓ≤n all marked forms reduce to t, so one can choose t≠0. At ℓ>n there are at most n excluded starting residues at each G. The slopes (1,2i) are pairwise nonproportional. The [finite-complexity asymptotic for linear equations in primes](https://annals.math.princeton.edu/2010/171-3/p08), unconditional here by the [inverse](https://annals.math.princeton.edu/2012/176-2/p11) and [Möbius orthogonality](https://annals.math.princeton.edu/2012/175-2/p03) theorems, gives infinitely many positive solutions with G large enough that every gap is positive. Adding G to all half-gaps cancels from the first subtraction and multiplying them by A commutes with every subsequent absolute difference. Since A is odd, it preserves every finite 2-adic valuation and does not produce or remove zeros.

For the version without dilation, start from h_i with even point offsets 2H_i whose translates avoid zero at every odd prime ≤n. Set A=1 in the formulas, but constrain G to vanish modulo every odd prime ≤n. Then the original admissible residue sets at small primes are unchanged, and the same argument gives the exact deeper values. For example, if an integer lift was originally certified on a wheel containing every odd prime ≤n, those are all the local tests needed. If a fixed composite buffer is stipulated, specialize once to a sufficiently large admissible G_0 and use a separate guard prime greater than the span plus both buffers for each buffered site. The guard congruences depend only on t and G modulo those primes, preserve admissibility, and leave two nonparallel free parameters, exactly as in the four-site transfer.

## What the lift rules out

A local obstruction based solely on the difference triangle of an arbitrary *selected* sequence of odd primes cannot use primality to improve on the purely integer condition, up to an odd dilation. The active condition in Gilbreath is that every omitted prime must be accounted for. Even a zero-free lift with a fixed composite buffer proves nothing about the prime-2 column, and removing an unbounded number of unmarked sites is not included in the finite guard argument. In the [actual span-116 witness](https://github.com/eliottcassidy2000/math/blob/49e94addc60ff6816c67b423c751a342510b91fc/research/littlewood-gilbreath-actual-span116-optimum-and-first-start.md), it is precisely the stronger certification of every intervening site that makes the record a consecutive-prime result.
