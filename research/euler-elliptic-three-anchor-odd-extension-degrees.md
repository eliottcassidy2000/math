# Three root-dependent anchors at odd extension degree

[Gauss's three-anchor recipes](https://github.com/eliottcassidy2000/math/blob/924b371af74d21ba2c6658c27afa58c02827ec1f/research/gauss-elliptic-three-root-dependent-anchors-prime-fields.md) work unchanged over every F_q with q=p^(2m+1) and p≥43. They read the signed trace and root count via one unlabeled cyclic-triangle count. The construction is local.

The single-class injections and separation of the 3-root band in that proof use only that q is odd and at least 43. For the other two bands put y=k−(q−1)/2 in the zero-root case and z=k−(q−1)/2 in the one-root case. Their outputs collide exactly when

    (y+z) [3(y−z)+1] = 2q,

where |2y−1|≤2√q and |z|≤√q. Hence the factors are bounded by 2√q+1/2 and 6√q+5/2. Both are strictly smaller than p^(m+1): the ratio p^(m+1)/√q=√p≥√43 and 6+(5/2)/√43<√43. Neither factor can carry more than m copies of p, but the product needs 2m+1. This is a valuation proof, not an assumption that q is prime.

## What changes at even extension degree

For q=Q² with Q=p^m and p≥43, the same recipe has exactly one formal collision in the Hasse band. Indeed each factor is smaller than pQ, so each must have valuation m. The first factor is at most 2Q+1/2 in absolute value. Since the product is 2Q² the only possible ordered pairs are (±Q,±2Q) and (±2Q,±Q) with matching signs. In the second case y+z=±2Q; the integer Hasse bounds give y=z=±Q, so the second factor is 1, impossible. For the first case take s=±1 with 2sQ≡1 mod 3. Then the pair of Hasse-admissible integers is

    y = (5sQ−1)/6,   z = (sQ+1)/6.

The corresponding traces are (4−5sQ)/3 and −(sQ+1)/3 respectively. This is a formal collision of the board on the Hasse-admissible menu; no claim about realization by actual models is needed for the odd-degree theorem.

The same three-anchor family admits a small exact control: varying the position of the positive-and-root anchor in the transitive order makes the added constant b equal to 0, 1, or 2. The collision equation becomes the same factorization with right-hand side 2(q+1−b). Checking signed divisors against the Hasse inequalities gives a direct test of each recipe, without enumerating curves. In particular any prime divisor of q+1−b exceeding 6√q+5/2 certifies a clean choice. The b=1 odd-degree proof does not need such a prime.
