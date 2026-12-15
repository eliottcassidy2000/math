# Long all-on-rail prime slabs have an exceptional set of starting primes

An on-rail gap at height H is 2(1+Ht) with t a nonnegative integer. The [uniform off-rail sieve](https://github.com/eliottcassidy2000/math/blob/ab83d5dcc6e81e28b3ad9c974188585bcb904fe8/research/gilbreath-three-loss-short-interval-forces-off-rail-gaps.md) shows that no sufficiently large physical interval of length 2x^(21/40) can be entirely on rail for H above an absolute constant. Here the range is much shorter at almost all **starting primes**, not all starts. No RH or GRH is assumed.

Fix 0<ε<1/2 and Y=ceil(X^(2/15+ε)). There are absolute H0 and some c>0 such that the number of primes A in [X,2X] at which an entirely on-rail consecutive-prime slab with height H≥H0 can begin and have span at least 2Y is
```
O_ε( (X/log X) exp(−c(log X)^(1/4)) ).
```
The same bound holds for candidate prime starts even if different starts are allowed to choose different heights. The union of the physical intervals of *all* such slabs lying entirely in [X,2X] has length O_ε(X exp(−c(log X)^(1/4))). Thus in the growing-slab regime H≥κL, with L its number of gaps and fixed κ>0, the scale L≫_κ X^(1/15+ε/2) already forces this exceptional set for large X. This is not a numerical restriction on the original fixed L, or an exclusion of every prime start.

## One bad-window set works for every height

Call an integer x in [X,2X+Y] bad if π(x+Y)−π(x)<Y/(2 log X). [Guth–Maynard, Corollary 1.4](https://arxiv.org/pdf/2405.20552#page=3), bounds the number of bad integers by O_ε(X exp(−c(log X)^(1/4))). Apply it on two dyadic windows if needed, with exponent slack ε/2 to accommodate the fixed Y.

For a nonbad x count gaps among primes in (x,x+Y]. There are at least Y/(2 log X)−1. At most Y/D disjoint gaps are longer than D, for D=ceil(C log X) and a large fixed C. For each even d≤D the interval Selberg bound for n,n+d gives O(Y S(d)/log²Y) prime pairs, uniformly in the position; actual consecutive pairs are a subset. The [same affine singular-series sum](https://github.com/eliottcassidy2000/math/blob/ab83d5dcc6e81e28b3ad9c974188585bcb904fe8/research/gilbreath-three-loss-short-interval-forces-off-rail-gaps.md) gives sum_{d=2+2Ht≤D} S(d) ≪ D/H+1+log(2D), uniformly in H. Since log Y is at least (2/15) log X, the number of short on-rail gaps is O((Y/log X)(1/H+log log X/log X)) for fixed C. Choose H0 and then X sufficiently large. The long and short on-rail gap counts together are below Y/(3 log X), independently of H; there must be an off-rail gap. This is why no union bound over heights is needed.

## Thicken before restricting to prime starts

If a slab begins at A and spans at least 2Y, then every integer x in its first Y positions has (x,x+Y] within the slab. Thus every such x is bad. Partition the integers into fixed bins of length floor(Y/2). The entire bin immediately after the one containing A must be bad. There are at most O(number of bad integers / Y) such full bins; the previous bins cover all possible A. By the [Brun–Titchmarsh interval bound](https://doi.org/10.1112/S0025579300004708), each covering bin contains O(Y/log Y) primes. This gives the claimed exceptional count among prime starts, including clustered exceptions. For the union statement, a slab of span at least 2Y lies in a bad run and at most its last Y omitted starts: trim the final Y positions of each slab and every remaining integer is bad. Any component of consecutive bad integers that contains such a trimmed slab has length at least Y, so extending its right endpoint by Y grows its length by at most a factor two. The union bound follows, independent of overlapping slabs.

For the L-scale statement, disjoint pairs of successive gaps cannot both be twin gaps above 3, so the span is at least 2(H+2)floor(L/2). With H≥κL this exceeds 2Y once L is a large enough multiple of X^(1/15+ε/2). Fixed L does not grow with X, so this argument alone gives no finite endpoint fence for the currently marked slab.
