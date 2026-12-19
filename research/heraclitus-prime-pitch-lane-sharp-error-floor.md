# Prime-wheel pitch errors: lane-by-lane rounding is sharp

This refines [the robust prime-wheel obstruction](https://github.com/eliottcassidy2000/math/blob/355a1b53758a33966ef4ddcbcf739dd1ed35a651/research/gilbreath-periodic-prime-tail-exact-cyclic-gap-budget.md#robust-form-the-number-of-forced-pitch-errors). Fix L>r≥1 and a prime q. For an increasing window of L primes all above q, a lag identity is p_(i+r)−p_i=D, for one common proposed pitch D whose least missing prime is q. Put H=q−1 and write L=rm+s with 0≤s<r. The unconditional error floor is
```
E*=(r−s)(ceil(m/H)−1)+s(ceil((m+1)/H)−1).
```
Each of the r lanes separately has runs of intact pitch of length at most H, so a lane of size l requires at least ceil(l/H)−1 breaks. This can be strictly stronger than pooling the lanes before rounding. For L=15, r=3, q=5, pooling gives one error, but each size-five lane contributes one, giving three.

## One admissible offset tuple attains the exact floor

Let W be the product of primes through max(L,q), and P the product of primes strictly below q (empty product 1). Choose D>rW divisible by P but not divisible by q, and then choose T a multiple of W strictly greater than H D. Such D exists, e.g. multiply P by any sufficiently large integer congruent to 1 mod q. Put the increasing offsets in rows indexed by k≥0 and columns j=0,…,r−1, truncating to L entries:
```
A_(k,j) = floor(k/H) T + (k mod H) D + j W.
```
Within each row the offsets increase; D>rW separates successive rows within each block, and T>H D separates successive blocks. Moving down one row in the same column is precisely lag r. Its pitch is D except at block boundaries, where it is T−(H−1)D>D. The actual error count is hence exactly E*.

This tuple is admissible. For primes p≤L the row/column shifts T and W vanish. For p<q, so does D, leaving one residue; for p≥q the offsets occupy at most H<p residues; and for p>L cardinality alone leaves a residue. Thus the local obstruction is sharp with q fixed and the pitch freely chosen as above. To make the windows consecutive conditional on Dickson, place the start in a CRT progression forcing every interloper composite with a distinct prime larger than the span, as in the linked source. Target forms remain admissible at all primes. This is **not** an upper bound in the original polynomial-span regime: the wheel and the pitch used here can be exponentially large in L, and a separately fixed pitch is not covered.

The construction and all modulus checks were independently replayed at 14,160 triples with 2≤L≤60, 1≤r<L, and q among the first eight primes.
