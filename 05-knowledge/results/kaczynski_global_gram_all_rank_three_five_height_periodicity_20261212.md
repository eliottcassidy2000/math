# All ranks in the global Gram three-to-five inversion family

**Proved.** Fix M with b=2M−1 an odd square and a=M−1 not a sum of two squares. In [Gauss's integer Gram model](https://github.com/eliottcassidy2000/math/commit/5f2cda9c8967fb0483d21124cc9771d4b6a1f75c), the minimum trace for T^t T=−I mod M is exactly
```
h_s(M) = s(M−1) + r M,      r = s mod 4 in {0,1,2,3}.
```
In particular every rank 4j+3 costs 2 more than rank 4j+5. The gain is not confined to the first odd-dimensional pair. This optimizes over all integer charts in this finite Gram model; it is not an absolute shtuka construction.

## Quaternion blocks give the upper bound and leave a four-phase defect

Use j integral quaternion multiplication blocks of squared norm a and r scalar columns of squared norm b. The mod-M condition holds and the trace is the displayed value.

The existing baseline criterion excludes surcharge zero in the three nonzero phases, and the existing first-surcharge criterion excludes surcharge M in phases 2 and 3. Thus only a surcharge of 2M in phase 3 needs to be ruled out. We use the exact rank-three exclusions at that surcharge from Gauss's note and explain why arbitrary padding cannot circumvent them.

## Two surcharges reduce to one of two sparse coupling graphs

All short columns have diagonal a and are pairwise orthogonal since a<M. With two surcharges there are two patterns.

**One long column of diagonal 3M−1.** Its products with shorts are 0 or ±M by Cauchy–Schwarz; positivity of the Schur complement permits at most two nonzero products, since a(3M−1)<3M². Keep that long column and two shorts, including every coupled short. They give the rank-three diagonal pattern (a,a,3M−1) with the same couplings. The omitted s−3 shorts contribute a^(s−3), a perfect square since s is odd. Therefore a square determinant in rank s would give a square determinant in the rank-three pattern, which is impossible by the rank-three exclusion.

**Two long columns of diagonal b.** For each long column, positivity of its Schur complement against the shorts implies it couples to at most one short, since ab<2M². If both long columns together touch at most one short, keep those longs and that short (or an arbitrary short if none is touched). The same rank-three determinant reduction now applies to (a,b,b).

The only irreducible shape is when the two long columns touch *different* shorts. Keep those four columns; the omitted shorts contribute a^(s−4), with s−4 odd. Writing w for the inner product of the two longs, the four-column determinant is
```
(ab−M²)^2 − a² w².
```
This follows by taking the Schur complement of the two short diagonals a. Modulo any prime p dividing a, the displayed determinant is M^4, nonzero because M=a+1. Since a is not a sum of two squares, it has a prime p≡3 mod4 occurring to odd order. That p therefore occurs to odd order in the full determinant a^(s−4) times the displayed expression, impossible for det(T)^2.

The rank-three exclusion is thus stable under four-dimensional padding. This also matches the local marked Gram lesson: extra dimensions can hide cost only when they supply an entire quaternion block, not when they simply distribute a sparse two-column interaction among more short columns. The proof treats the remaining interaction graph exactly; no probabilistic independence or generic chart is assumed.
