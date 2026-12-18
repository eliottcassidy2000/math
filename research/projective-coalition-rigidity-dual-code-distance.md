# Dual-code distance pushes projective verifier rigidity past half order

The [elementary line-pencil bound](https://github.com/eliottcassidy2000/math/blob/d477100a8c44aabffa0238036fc76d45cc0e9a07/research/projective-coalition-sharp-rigidity-dual-hyperoval-threshold.md) makes the line-multiset description rigid up to half order, with dual hyperovals at the first even exception. At odd **prime** order, it reaches almost two thirds by using the whole pencil congruence as a codeword, rather than just testing whether a pencil has one visible line.

Let the plane order be q=p^m, and let D be the minimum distance of the p-ary code of line-labeled vectors whose sums in every point pencil vanish mod p. Equivalently it is the dual of the line-incidence code of the dual projective plane. In the earlier notation t=q+1−r, an optimizer with slacks not all divisible by q must satisfy

    t ≥ D(q+1)/(q+D).

Thus line-multiset rigidity is forced whenever t is strictly below that threshold.

## Proof: reduce at the first nonzero digit

For an optimizer the pencil sums of the nonnegative slacks h_l are divisible by q, and total slack is qt. If some slack is not divisible by q, let e<m be the smallest p-adic valuation among nonzero line slacks (ignore zero slacks). The vector h_l/p^e modulo p is a nonzero word of the indicated dual code, since every pencil sum after division is still divisible by p. Each nonzero coordinate is on a line whose original slack is not divisible by q. Therefore at least D lines are exceptional. One needs this first nonzero digit: reducing the original slacks mod p can miss an obstruction at a higher p-power.

For an exceptional line write h_l=qb+s with 0<s<q. At each of its q+1 points the other slacks have sum at least q−s. Each other line is counted once across these points, so qt≥qb+s+(q+1)(q−s), and h_l≥s≥q+1−t. It follows that qt≥D(q+1−t), proving the bound.

## Consequences and scope

- In PG(2,p), prime p, the [dual incidence-code distance](https://www.math.clemson.edu/~keyj/Key/KMM1_EUJC.pdf) is 2p. Hence every optimizer is a line multiset for integer t<2(p+1)/3. For example at p=31, rigidity holds through t=21 rather than the elementary half-order guarantee through t=16.
- In PG(2,p²), p≥5, the [embedded-antipodal-plane distance estimate](https://link.springer.com/article/10.1007/s10623-022-01131-2) gives D≥2p²−2p+5. Substituting proves rigidity up to 2q/3−O(sqrt(q)).
- In even Desarguesian planes, taking D=q+2 recovers the sharp half-order boundary, compatible with a binary hyperoval word. The unweighted code threshold alone need not be sharp in the odd case: a nonzero codeword still must lift to nonnegative slacks of the required total, satisfy the deeper pencil congruences, and give nonnegative point marks. Finding the first odd failure is a weighted lifting problem, not just minimum Hamming distance.

This is a local geometric coding criterion for repeatable-verifier masks. It supplies no prime-gap or shtuka-section bound.
