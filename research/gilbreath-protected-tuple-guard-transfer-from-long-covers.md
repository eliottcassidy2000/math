# A long covering can be moved off every wanted prime site

For the [shortest high-modulus five-gram hull](https://github.com/eliottcassidy2000/math/blob/8689208f20ee9f145b8b144326f138a0c204e422/research/littlewood-gilbreath-fivegram-sharp-hull-high-modulus.md) of span H=4M+1242, one can protect the full wanted tuple and preserve **any** fixed legal 31-wheel phase with only
```
O(M log₂ M / ((log M)² log₃ M))
```
additional distinct guard primes. All can be taken at most O(M log₂ M/(log M log₃ M)), below the hull scale. The logarithm subscripts denote iteration. This improves the [O(M/log M) guard bound](https://github.com/eliottcassidy2000/math/blob/bfce286393eea4b9d3a45c7d03f8b0d056f1bf07/research/gilbreath-small-guard-mixing-sublinear-demand-shortest-hull.md), using an unrestricted supply of intermediate primes. It supplies divisibility witnesses for unwanted sites, not primality at the wanted sites.

The transfer works uniformly for any fixed-size admissible tuple W⊂[0,H], with any assigned legal phase through a fixed base wheel containing all primes at most |W|. The tuple itself may move with H. For the hull in question |W|≤32, so the wheel through 31 suffices.

## Proof: translate a full cover, then delete the offending classes

Let K be a fixed upper bound for |W|. Use [Ford, Green, Konyagin, Maynard and Tao, Long gaps between primes, (1.2)](https://arxiv.org/pdf/1412.5029). In their notation Y(x) is the length of an interval covered by one residue class at each prime up to x. The bound Y(x) ≫ x log x log₃ x / log₂ x gives a full cover of [1,2H+1] by classes a_p mod p with p≤x, where
```
x = O(H log₂ H / (log H log₃ H)).
```
In what follows take x asymptotic in order to this expression, with sufficiently large constant. In particular x=o(H) and x²>H.

Consider translating the whole target hull by t∈[1,H+1]. If the prescribed guard offset at a base prime p is b_p mod p (the negative of its prescribed start residue), insist that t≡a_p−b_p mod p. These conditions fix one progression mod the base primorial Q. For each remaining prime p≤Z=(log H)^4, veto the at most K translation residues t≡a_p−w mod p, w∈W. This leaves every low prime in the full cover while keeping it off every wanted site.

**There are ≫ H/(log Z)^K such shifts.** Here is an elementary uniform estimate. Write ν_p≤K for the number of forbidden residues. For each subset of primes with product d, the count of shifts in the indicated intersection and the base progression is
```
(H/Q) product_{p|d}(ν_p/p) + O(product_{p|d}ν_p).
```
This uses CRT and the interval count in one residue class. Truncate inclusion-exclusion at an odd r near log H/(100 log log H), obtaining a lower bound. The sum of the interval errors is at most (r+1)(KZ)^r=H^(0.04+o(1)). The error in the truncated product is at most Σ_{j>r}λ^j/j!, with λ=Σ_{p≤Z}ν_p/p=O_K(log log Z) by Mertens' estimate. This is H^(−1/100+o(1)). The full density product of (1−ν_p/p) is ≫ (log Z)^(−K) by Mertens, since all non-base primes exceed K. Both errors are smaller than the resulting main term (multiplying the second by H/Q). All constants are uniform over W and the initial covering classes.

For every such shift keep precisely the translated guards that miss W. A discarded prime p>Z contributes at most 1+H/p potentially exposed offsets when its class is removed; it is discarded only when t is in one of at most K classes mod p. Across the allowed shifts the number discarded at that prime is at most K(1+(H+1)/p), even without a new sieve estimate. Dividing by the allowed shift count and summing, the mean number of potentially exposed sites is at most
```
O_K((log Z)^K / H) · Σ_{Z<p≤x} (1+H/p)^2
   = O_K(H (log Z)^K / Z).
```
The last step uses x≤H and Σ_{n>Z}n^(−2)=O(1/Z). Charging a hole more than once only increases this bound. Thus some shift leaves at most that many uncovered unwanted sites, which is o(x/log x) for the chosen x and Z. The fixed wanted sites themselves need not be covered.

For each residual unwanted site z, choose a separate prime p∈(x,2x] that divides none of the K nonzero differences z−w. Each difference has at most one prime divisor in this band because x²>H. The prime number theorem supplies ≫x/log x primes in the band, so a greedy assignment works. Installing the class z mod p protects every wanted site; it is allowed to cover other unwanted sites as well. The total number of guards is at most π(x)+o(x/log x), and the largest is at most 2x. The total CRT modulus consequently has logarithm O(x). The base phase is unchanged throughout.

The transfer keeps the physical tuple in one translated board; it does not assume independent survival at different offsets. It can be run without changing any tape or the hull. In contrast to the [large-guard disjoint-placement frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/90078eca8ce4fea51d364dbfc26a3054ccae2bd9/research/gilbreath-high-modulus-disjoint-hull-guard-frontier.md), the savings come from reusing many-site guards below the hull. A sufficiently large positive start in the constructed progression makes every guarded value properly composite. All wanted forms are still admissible, but their simultaneous primality does not follow. Nothing here proves Gilbreath's conjecture.
