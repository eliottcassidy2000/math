# Equal replication attains the global leading Hall read budget

The [weighted directional erasure rule](https://github.com/eliottcassidy2000/math/blob/bdec7ff4c0a8d53fd121cfbb18e7df66accc3650/research/mixed_prime_redundancy_with_repeated_sheet_counts_20261214.md) optimizes banks with a common integer multiplicity a. In fact **arbitrary multiplicity profiles cannot improve that leading coefficient**. Let L=log d, N=L/log L, and r=2e+b with r/N→β≥0. Among all robust banks, allowing any number of independent fields at each sheet prime, the sharp total extension degree is
```
[ min_(a in Z, a≥1) (a+2β+β²/a)/2 + o(1) ] · d L²/log L.
```
A uniform replication of an initial prime segment attains the minimum. This is a leading-scale statement, not an exact finite optimization or a uniqueness assertion for nearly optimal banks.

## All affordable directions have the same log reward at leading scale

Divide total degree by d. We only need to lower-bound banks of sheet cost O(L²/log L), since distinct primes already achieve that order. Their number of distinct prime directions is O(N) by the prime number theorem and the least possible sum of a given number of distinct primes. Among these directions, only o(N) primes are below L/(log L)² (by prime counting), and only o(N) are above L(log L)² (by the cost bound). Every selected prime is at most the total cost and so has logarithm O(log L). The intermediate primes have log(2p)=log L+O(log log L). Therefore uniformly for **every subset** J of the chosen directions,
```
sum_(p in J) log(2p) = |J| log L + o(L).
```
This step does not assume the multiplicities are bounded, nor that they are assigned in prime order.

## The most costly necessary protection is a sorted tail

Sort the chosen multiplicities in nonincreasing order c_1≥...≥c_t≥1, without yet assigning these reordered counts to actual primes. Fix small ε>0 and let s=floor((1−ε)N). Any set of at most s remaining directions has reward below log(2d) for large d. In particular t>s, and the adversary must be unable to erase the t−s least protected directions. Therefore
```
sum_(i>s) c_i > r.
```
Set a=c_(s+1). The head of length s has counts ≥a, and the entire tail has counts ≤a. For the purpose of a lower bound on price, rearrange the counts against the first t ordinary primes in increasing order: pairing greater multiplicities with smaller primes can only reduce the price, and the kth actual prime is at least the kth ordinary prime. The head then costs at least a times the sum of the first s primes. Among all tails with total multiplicity >r and each count at most a, the cheapest fills the available cheapest tail primes to capacity a first. In particular its cost is at least a times the sum from prime index s+1 through s+floor(r/a). Together the original price is at least
```
a · sum_(i≤s+floor(r/a)) p_i.
```
The bound from the first s terms shows a is bounded by an absolute constant depending on the fixed β and the comparison cost. Hence the prime number theorem, uniformly in the possible a, makes the normalized lower coefficient at least min_a a(1−ε+β/a)²/2. Let ε decrease. The equal-replication construction gives the matching upper bound already, proving the formula.

The winning integer increases from a to a+1 when β crosses sqrt(a(a+1)), because the difference of their coefficients is (1−β²/[a(a+1)])/2. Thus extra protection can favor several actual fields for each informative direction, but there is no leading advantage to a nonuniform mixture. The proof prices the fields themselves, not the size of a good prime or the discriminants of the auxiliary extensions.
