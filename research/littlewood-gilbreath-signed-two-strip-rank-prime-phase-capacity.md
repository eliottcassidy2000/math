# Odd-prime two-strip ranks survive all sign chambers; unit-phase counts do not

This extends the [binary two-strip overlap formula](littlewood-gilbreath-two-strip-rank-and-dyadic-xor-circuit.md) and separates it from the [odd-prime sign gauge and dual repair](littlewood-gilbreath-odd-prime-flat-cones-pascal-floor.md). It uses the original integer comparison signs, not claims of independence or uniformity for consecutive primes. The [vertical boundary question](https://github.com/eliottcassidy2000/abstract-structures/blob/cb665889ef48a52ff4f7cfe0b37ea9323e381e55/cards/marked-ray-escape/gilbreath-first-failure-terminal-collar.md) motivates comparing actual aligned reads instead of independent window histograms.

## 1. Exactly the same rank, with a different relation bank

Fix any complete assignment of signs, including arbitrary signs at exact ties, and form the linear signed triangle over a field. For an early strip at depth d, interval I=[a,a+L−1], and a later strip at depth d+k, interval J=[b,b+M−1], the rank of all outputs as linear forms on the top row is
```
L+M−length(J ∩ [a,a+L−1−k]).
```
Indeed the rows at a fixed depth are independent (each new starting column has a distinct leading endpoint, with nonzero coefficient). Expand every deep row in the full depth-d row basis. In that basis the output starting at j has exact first and last nonzero indices j and j+k: each extreme has a unique path with a unit coefficient. A combination of distinct deep outputs with first and last nonzero starting indices j0,j1 therefore has extreme indices exactly j0,j1+k, regardless of internal cancellations. Thus its support fits I iff all deep starts with nonzero coefficients are in the displayed eroded intersection. This proves the result for arbitrary signs and for nonzero weights more generally, not merely flat chambers. It also identifies explicit relations: expand each wholly contained deep output in the selected early basis. Their rank is sign independent; their coefficients are not.

For the actual absolute-difference triangle, a window of constant residue mod p is equivalent to all its adjacent children being zero mod p, independently of signs. Lift both windows down one depth and shorten each by one to apply the rank formula. The rank is a property of a signed *linear chart*, not a probability for residues conditional on its real inequalities.

## 2. One shared prime-phase word has an exact capacity

For a bank with r independent tests on N−1 half-gaps, write the gap residues as (s_(i+1)−s_i)/2 for N consecutive prime phases s_i, all nonzero mod an odd p. The same map on full phase vectors has rank r (the difference map to gaps is onto). Its kernel K has dimension N−r and contains the constant words. Under independent uniform unit phases the probability of passing is
```
|K ∩ (F_p^*)^N| / (p−1)^N ≤ (p−1)^(-r).
```
Projection onto N−r information coordinates of K is injective, proving the bound. Equality holds precisely when K is the space of words constant on the blocks of an explicit partition of the N coordinates. To see this, with equality every tuple of nonzero information coordinates is allowed. A dependent coordinate cannot be a linear form with two or more nonzero coefficients: it can be made zero with all inputs nonzero. For an even number of terms pair 1 and −1. For an odd number use (1,1,−2) and pair the rest, then divide each term by its nonzero coefficient. Each dependent coordinate must therefore copy an information coordinate up to a nonzero scalar, and the all-ones word forces that scalar to be 1. Conversely a partition imposes exactly those copy relations and attains the bound. This is an equality-partition dictionary, not just a rank estimate.

An exact alternative computation is the dual weight enumerator: for the row space W of the matrix acting on prime phases, the probability is
```
p^(-r) Σ_(w∈W) (−1/(p−1))^wt(w).
```
This follows by averaging additive characters, whose mean on a uniform nonzero coordinate is −1/(p−1) for every nontrivial frequency. Plain uniform **gap** residues instead give p^(-r), independent of W. These are two reference models; after freezing real signs, applying independently sampled phases is not conditioning on actual primes or on the real chamber.

## 3. Actual p=3 replay and a sharp finite chart witness

For each complete seven-gap packet starting at an odd prime greater than 3 and ending by 2,000,000, test width four in row 1 starting at offset 0 and width four in row 2 starting at offset 1. Test constant residue mod 3 without prescribing its color. The lifted zero bank is rows 2 and 3, each width three at offsets 0 and 1. The erosion overlap has length one, so all charts have rank five. Use the actual real comparison signs (choose + at ties), and freeze that chart for the unit-phase reference. Normalize the first of eight prime residues to 1 by common multiplication by −1 when necessary; it leaves 128 phase tuples. A fixed chart admits at least one and at most four. All four counts occur:

| Allowed phase words out of 128 | Actual windows with that chart capacity | Actual joint runs |
|--:|--:|--:|
|1|56446|52|
|2|82723|1764|
|3|9698|375|
|4|57|3|

Capacity four first occurs at starting prime 13451. The total is 148924 windows and **2194** joint runs. The frozen-chart shuffled unit-phase control sums to **1962.609375**, compared with **612.855967…** for uniform gap residues. The overall proximity of the first control hides substantial stratification: the capacity-one charts alone would predict 441 joint runs but exhibit only 52. Thus neither raw rank nor matching the aggregate expectation establishes independence. This is a small finite actual-prime replay; there is no conclusion about uniform divisibility runs at large depths.

Replay recipe: sieve to 2,000,000, discard 2, start at the index of 5 or later, and keep packets with eight primes. Begin with the seven identity coefficient vectors. At each update take the actual absolute difference of adjacent half-gap entries, and the right-minus-left difference of their coefficient vectors times the actual comparison sign, reduced mod 3. The six lifted rows described above test the real joint event directly. For the reference, for each of the 128 phase words (first phase 1, remaining phases 1 or 2), compose consecutive differences divided by 2 with those six vectors and tally simultaneous zero. Normalizing each vector's first nonzero coefficient to 1 allows caching (256 distinct ordered banks in this replay).
