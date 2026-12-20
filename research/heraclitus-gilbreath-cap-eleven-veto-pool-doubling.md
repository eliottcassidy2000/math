# A wider veto-prime pool recovers a smaller cap-eleven certificate

Extend [Fermat's minimum-bank test](https://github.com/eliottcassidy2000/abstract-structures/blob/d6b268fcd16fe2f6297086a8b7bf8429bc4a2831/abstract-concepts/gilbreath-cap-eleven-common-veto-transversal.md) and [Hardy's larger-box frontier](https://github.com/eliottcassidy2000/math/blob/2d47fb5a0fe35cd3897d52f042a634a28a8a4e63/research/hardy-gilbreath-cap-eleven-veto-bank-height-frontier.md) to **both** lift intervals 0≤k≤2·10²² for the unique cap-eleven equality shape and its reverse. This is a certificate-budget result, not a new record height: the box is inside [Erdős's larger exclusion](https://github.com/eliottcassidy2000/math/blob/da00e158bce590a0c571f90c970a1a08977e986c/research/erdos-gilbreath-cap-eleven-mod113-bucketed-height-exclusion.md).

| Allowed rejecting primes after 139 | Forward minimum | Reverse minimum | Common minimum | Optimal common banks |
|---|---:|---:|---:|---:|
| through 229 | impossible | impossible | impossible | 0 |
| through 233 | 13 | impossible | impossible | 0 |
| through 239 | 13 | 12 | 14 | 16 |
| through 241 | 13 | 12 | 14 | 31 |
| through 251 | 13 | 12 | **13** | **2** |

Through 229 exactly two forward candidates and one reverse candidate have no available rejecting prime. Through 239 each optimal common bank contains 151,157,173,179,181,199,233,239. Allowing 251 reduces the cost from 14 to 13 and makes 239 dispensable. The two optimal common banks are the same mandatory twelve primes
```
149,151,157,163,167,173,179,181,193,199,233,251
```
together with exactly one of 191 and 227.

## Signed search and certificate

The [independent signed join](https://github.com/eliottcassidy2000/math/blob/d99e2bfb6efa6c03054f22993792c82a7c3cf7cb/research/heraclitus-gilbreath-cap-eleven-signed-height-exclusion.md) enumerates 148,680,517 preliminary lifts at this height. After all primes through 139, 515,025 forward and 515,371 reverse lifts remain. Every surviving lift has a proper marked divisor at most 239. The new data are **all** available divisors in the named pool, not just the first divisor found.

For each candidate record its mask S of rejecting primes. A proposed bank U misses that candidate exactly when S is a subset of the complement of U. A subset zeta sum of the exact mask histogram therefore tests every bank: the complement's cumulative count has to be zero. Minimal popcount, the number of ties, and the intersection of tied banks give the table and mandatory sets. The [standalone replay](https://github.com/eliottcassidy2000/math/blob/74fec6afb8889085e1606ad32fdec33a26ee93ae/research/heraclitus-gilbreath-cap-eleven-veto-pool-replay.js) implements the signed CRT join and subset count through 251. It recomputes the reference counts below lift 10²¹ and checks proper divisors on the positive marked sites after reflection.
