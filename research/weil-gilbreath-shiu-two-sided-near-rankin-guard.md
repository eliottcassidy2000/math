# A cheaper two-sided guard for genuine Gilbreath exit prefixes

The [guarded Shiu exit construction](https://github.com/eliottcassidy2000/abstract-structures/blob/7ee7a6ca2555b042c02a0c88ff3ab0912b1d808d/abstract-concepts/gilbreath-shiu-exit-hot-prefix-efficient-guard.md) protects D half-gap units using an odd modulus factor H with log H=O(D). A sparse interval sieve with a retained center gives a strictly stronger guard: for arbitrarily large H there is a reduced odd class a modulo 2H such that
```
a ± 2j is not reduced modulo 2H for every 1≤j<D,
D ≫ log H · log_2 H · log_4 H / log_3 H.
```
The subscript denotes iterated logarithm. For each such fixed modulus, arbitrarily long genuine in-class prime strings give arbitrarily late exit prefixes with every entry at least D. The improvement is in the cost of the modulus, **not** a bound for the first location of a sufficiently long prime run, a uniform prime-gap bound, or an obstruction at the prime-2 wall.

## Keep one survivor and cover the others

Use [Ford–Maynard–Tao, Chains of large gaps between primes, Theorem 2](https://www.ford126.web.illinois.edu/wwwpapers/primegaps_chains.pdf#page=5), with B0=1, a fixed A>1 and a sufficiently small fixed ε. For large x take y of order x log x log_3 x / log_2 x. Choose the indicated forbidden class b_p modulo each p≤x. In (x,y] the surviving set T has cardinality bounded above and below by constant multiples of x/log x; its intersections with relative intervals of length η are O((η+ε)x/log x). First fix A, then take η,ε small relative to the lower-bound constant and the interval upper-bound constant. The two endpoint strips of relative width η then cannot contain all the survivors. Choose a survivor t0∈[ηy,(1−η)y].

Give each t∈T minus {t0} a distinct fresh prime q_t between y and 2y. There are enough by the prime number theorem. At small primes impose a≡t0−b_p modulo p. At a fresh prime impose a≡t0−t modulo q_t. The former residues are nonzero because t0 survived; the latter are nonzero because 0<|t−t0|<y<q_t. The CRT class a is thus reduced modulo the product Q of the small and fresh primes, and a is odd because 2 is included. Put H=Q/2.

Every nonzero difference v with |v|<ηy/2 has t0+v in (x,y]. If that integer was sifted out, its original small prime divides a+v; if it survived, its private fresh prime divides a+v. This proves the stated two-sided guard by taking D=floor(ηy/4). Since there are O(x/log x) fresh primes of log-size O(log x), while the original primorial has log-size asymptotic to x, log H is of order x. Substituting in the formula for y gives the claimed gain. The retained center is essential: an ordinary completely covered interval supplies no reduced class for Shiu.

## Transfer to the actual iterated differences

By [Shiu's congruent-prime strings theorem](https://doi.org/10.1112/S0024610799007863), the reduced class a modulo 2H contains arbitrarily long strings of consecutive primes, at arbitrarily late positions. Extend such a string maximally, and start beyond the finitely many guard primes. The first out-of-class prime exists by Dirichlet's theorem and its positive half-gap g to the last in-class prime has cyclic distance at least D from HZ. Before that append, the right frontier starts with one entry per in-class half-gap, all in HZ. Folding the exit half-gap successively against those lattice entries preserves dist(g,HZ), producing the hot prefix. The older frontier is still free to cancel this residue before the prime-2 wall; the construction controls neither those older entries nor the actual height of the first such run as H varies.

The [guarded entrance](https://github.com/eliottcassidy2000/abstract-structures/blob/3bbb17190984add09f38446f5f0ecf26490a250e/abstract-concepts/gilbreath-shiu-guarded-entrance-residue-debt.md) gives the matching entrance-residue interpretation. The [arbitrary lattice feed](https://github.com/eliottcassidy2000/abstract-structures/blob/140c29fa3dc5090dbe088ecabf5ab22041082b46/abstract-concepts/gilbreath-arbitrary-lattice-feed-and-prime-witness.md) supplies the local fold invariant; the [exact observation archive](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/exact-vs-noisy-traces) suggests keeping the one legal center separate from the excluded observations. No hypothesis on simultaneous prime tuples is used.
