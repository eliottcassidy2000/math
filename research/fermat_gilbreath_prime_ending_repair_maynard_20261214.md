# Prime-3 ending repair has an unconditional density obstruction

Let b_i=(p_i-1)/2 mod 2 for consecutive odd primes, starting at 3. A prime-ending edit changes one mod-4 residue symbol, not a prime itself. For the prefix ending at X let N be its length. For a half-gap difference row d (the raw half-gaps have d=0), let R_d(X) be the fewest prime-ending edits that make the whole row even.

**Result.** There are positive constants c,C, independent of the depth, such that for all sufficiently large X, uniformly for P=2^ceil(log2(d+1)) <= c log log X,
```
R_d(X) >> N exp(-exp(C P)).
```
Consequently each fixed depth needs a positive proportion of all prime endings changed. For a sufficiently small absolute c', uniformly for d <= c' log log X it needs at least N^(1-o(1)) changes. This is an assertion about repair distance on the actual anchored prefix, not a proof of Gilbreath, a bound on the count of presently odd cells, or a statement about every interior window.

## The counting transfer

Write E for forward shift; raw half-gap parity is (E+1)b and row d parity is (E+1)^(d+1)b. If an edited tape makes the latter vanish throughout its domain, then so does its (E+1)^P difference. Since P is dyadic, this means b_(i+P)=b_i for every valid i. No boundary extrapolation is used: multiply the forward difference by (E+1)^(P-d-1) only where defined. Thus the repair cost is at least distance to P-periodic tapes. At d=P-1 this is equality by Hadamard's shifted-strip identity; at other depths the valid words may be more restricted, as in [Gauss's decoder](https://github.com/eliottcassidy2000/math/commit/ea7c6dd6d49fb659a2443164db457b46c9be591f).

Let C_0,C_1 count all length-P constant blocks of each color in any binary tape, including overlaps. Every P-periodic candidate has the same number k of ones in every length-P block. A zero block costs k candidate mismatches, and a one block costs P-k. Each changed position belongs to at most P of the counted blocks. Therefore
```
distance >= (k C_0+(P-k) C_1)/P >= min(C_0,C_1).
```
Equivalently, pair opposite-color blocks: each block visits all P phase addresses, so each pair requires one changed site per phase; counting with multiplicity is essential. The second inequality is sharp using the constant templates on suitable tapes. No independence or equidistribution by *prime index* is required. For multiple residue classes, the same argument gives sum(C_a)-max(C_a) against any P-periodic candidate.

Apply [Maynard, Dense clusters of primes in subsets, Theorem 3.3](https://arxiv.org/pdf/1405.2593#page=3) with modulus 4, classes 1 and 3 separately, and m=P-1. Fix the span constant (e.g. epsilon=1/2). The theorem gives at least c_0 pi(Y)/8^exp(C_0 m) starts of each color with span at most (log Y)/2, uniformly for m <= c_1 log log Y. Use Y=X/2 so none of these blocks runs beyond the prefix. The prime number theorem gives pi(Y) comparable to N. If P <= c_2 log log X with C c_2<1, the loss in the exponent is O((log X)^theta), theta<1. This establishes the uniform N^(1-o(1)) lower bound for d <= c' log log X, because P<2(d+1) except equality of the operands at a dyadic point. For P=1 one may simply use Maynard with m=1 and truncate. The imported result uses Maynard's sieve on averaged admissible sets with a penalty for off-residue primes; a theorem just giving many primes in a class without consecutiveness would not suffice.

## Finite check and limitation

First one million **odd** primes, endpoint 15485867: for P=1, 16, 64, 1024, the exact nearest-periodic repair costs are 499798, 498438, 496634, 486824 respectively. At P=64 there are 500499 unequal shifted pairs. Neither class has a constant 64-block in this sample (maximum runs 16 and 15), so the period-64 analytic argument is asymptotic, not an explanation of that observed cost. The run-count estimate can be much weaker than chain majority at finite width.

A word with one long zero block followed by one long one block has large nearest-periodic repair but only O(P) unequal P-shifted pairs, thus a large repair lower bound cannot by itself certify density of odd output cells. In particular the exact decoders and sparse-audit costs do not furnish a route to an all-even row via a small global edit at any low depth. They do not rule out a different, bounded local cover or settle the integer apex.
