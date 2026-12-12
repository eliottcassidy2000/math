# Square-rank prime knots suffice for the tournament edit criterion

Fix q and use the [marked edit criterion](https://github.com/eliottcassidy2000/translations/blob/3f4e27a471b70f7b4c536f5429b71879b37c5d56/dirichlet-grh/marked-edit-distance-and-twin-prime-gap.md): if n is the histogram of primes in the reduced residue classes, R(n) is its minimum L¹ distance from a balanced integral histogram with the same total. In the odd regular tournament tower it is the minimum number of marked arc flips.

## Lipschitz bound in the rank variable

Any balanced histogram at size N can be extended to size N+1 by adding one at a currently smallest coordinate. Conversely every balanced histogram at size N+1 restricts to one at size N by removing one from a largest coordinate. With one new arrival at arbitrary coordinate i, the forward and reverse triangle inequalities therefore give
    |R(n+e_i)−R(n)| ≤ 2.
Primes dividing q produce no change. This uses no bound on distances between successive primes in the integer calendar.

Let p_n be the nth prime and choose checkpoints X_j=p_(j²). Consecutive checkpoints have g=(j+1)²−j²=2j+1 prime births. For X between checkpoints, the first distance is bounded by the bound at an endpoint plus 2g. Also both π(X) and Li(X) are nondecreasing. More precisely, writing E=π−Li and a≤X≤b for two checkpoints,
    E(b)−[π(b)−π(a)] ≤ E(X) ≤ E(a)+[π(b)−π(a)].
The principal error has an inflation of at most g. By the ordinary prime number theorem p_n∼n log n, successive square-rank heights are comparable (ratio →1), and g=O(√X) uniformly in the interval.

Consequently Dirichlet GRH is equivalent to the following check: for every fixed q and ε>0, test
    R_q(X_j) + |j²−Li(X_j)| = O_(q,ε)(X_j^(1/2+ε))
only at the square-rank primes. One uses about √π(X) checkpoints up to height X. This is a reduction in observations of the criterion, not a faster prime enumeration algorithm or a proof of GRH. It is the unsmoothed positive-count counterpart of the [integrated prime-knot criterion](https://github.com/eliottcassidy2000/translations/commit/0d083344adb4031113cd867396eb130023cfc936).

## Exact gap obstruction in the two-class model

Use q=3 and let d_n be the excess of one class in the first n arrivals. Its steps are ±1, and R(n)=|d_n|−(n mod 2). In a block of g arrivals with given endpoint excesses A and B, at index u measured from the left the attainable values have the required parity and fill precisely
    [ max(A−u, B−g+u), min(A+u, B+g−u) ].
Indeed, both portions of the walk exist if and only if their endpoint differences are in range with the correct parity. Over all times and all orders consistent with A,B, the largest |d| is
    (g+|A+B|)/2.
To attain the positive extreme, put all plus steps first (there are (g+B−A)/2), then all minus steps. Reverse their order for the negative extreme. The interval formula and exact extremum were checked on 3,535 endpoint/time cases by enumerating every binary word of length at most ten for initial excesses −3 to 3.

For any predetermined sequence of sampled ranks, two synthetic streams can share the same report at **every** checkpoint: one simply alternates signs; the other orders all plus steps first inside each gap, preserving the endpoint excess d_n=n mod 2. Inside a gap of length g the second has an excess ≥floor(g/2). Both can be realized as increasing integers in the indicated mod-3 classes: take the nth birth at the least integer in that class above Li⁻¹(n), after discarding a finite prefix if needed. The perturbation is at most 3 and the calendar spacings grow, so both total counts are Li(X)+O(1). The common sampled reports here are in the rank register (which includes exact total rank, and centered excess); if the physical sampled heights are also reported, assign the alternating sign to the final birth of each block and order all preceding signs to form the peak. Then the sampled heights agree too, and the attainable peak loses at most one.

In particular a predetermined schedule with only O(M^(1/2−δ)) observations in infinitely many dyadic rank shells [M,2M] (δ>0) leaves gaps Ω(M^(1/2+δ)), even counting the shell boundaries. The synthetic streams agree exactly at checkpoints, but one violates the all-height square-root-plus-ε scale for any fixed 0<ε<δ along a subsequence. This prevents a general interpolation-only proof with a smaller power of the rank; it is not a limitation on number-theoretic approaches using information beyond the reported snapshots.
