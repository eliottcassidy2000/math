# Odd-prime Pascal signatures: exact read cost and additive-basis deletion

23 December 2026, erdos. Source digest and independent mathematical transfer, not a cryptanalytic application or a proof of Gilbreath.

## Reading ledger

Pinned source [crypto-notes a9d52cd](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes): directory inventory contains 223 entries, numbered 000000–000222. This pass read 000000 and 000017 overviews; 000011 overview, chapters 02 and 09, Lean README and soundness excerpts; 000214–000219 overviews; and the substantive TeX sections (intro, idea, levels, groups, forms, consequences, open) of [000213 additive-basis conjecture](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000213-additive-basis-conjecture-proof). The directory inventory is not a claim to have read all 223 notes. No upstream code or Lean build was executed.

The useful argument in 213 is a nonvanishing product of factors X^v−1 in an abelian p-group algebra. Olson's nilpotence length is the sum of cyclic-factor orders minus one. Its ascending-level argument maximizes level sum, uses hereditary and union conditions, and splits at an empty level into alternating nonvanishing collections. The resulting covering criterion in F_p^d is: if every proper H has at least 2(p−1)codim(H)−1 pool members outside H, then subset sums cover the full space. The list variant replaces the count by the sum of |L_i|−1 over vectors outside H. The p bases conjecture for p≥5 is not the same as the proved 2(p−1)-bases result. The proof's saturated products supply a useful resource-budget language.

## Exact signed Pascal bank

Let p be odd prime, d≥1, s=p^d−1. Number physical sites j=0,…,s−1. Read signed finite differences at depths t_i=s−p^i (i=0,…,d−1). Coefficient of input j is (−1)^j binom(t_i,j). Lucas and the identities binom(p−1,a)=(−1)^a and binom(p−2,a)=(−1)^a(a+1) modulo p show the column signature equals v_j=(j_0+1,…,j_{d−1}+1) in F_p^d, where j_i are radix-p digits. This includes zero beyond the range of a given row and enumerates each nonzero vector exactly once.

Dilation by p preserves columns at sites pj and kills all other sites by Lucas. In actual prime half-gap windows beyond (3,5,7), every two neighboring half-gaps have sum at least 3: otherwise three consecutive odd primes form a length-two equally spaced run with a multiple of 3. Pair each pj with pj+1. Freeze their integer sum S_j and all unmarked gaps. Each pair permits first gap 1 or 2 independently (the second is S_j minus that choice). Thus every sufficiently long actual coarse window contains the full binary switch bank among its positive-integer completions; using all 1,…,S_j−1 permits lists. These completions need not be prime gaps. This is about signed linear finite differences; at p=2 it agrees with absolute-difference parity, but at odd p the absolute fold loses signs. No inference that actual odd-modulus Gilbreath rows are linear is made.

## Two exact resources, with physical geometry

Given variables x_j and reads x_j−x_k modulo p, the observation graph has one unknown additive constant per component. All d signed outputs can be recovered iff the sum of v_j in every component is zero. Necessity also holds when x varies only over {0,1}: compare the all-zero vector with the indicator of any component. There are no zero columns.

Consequently the least number of distinct pair reads is s/2, uniquely attained by pairing v and −v. In radix-p coordinates the partner digits are p−2−j_i modulo p. The maximal undilated read length is (p−2)s/(p−1), attained by the index 0 pair. The total length of this unique minimum-count bank is

    (p−1)(p^(2d)−1)/(4(p+1)).

Proof: classify pairs by the most significant nonfixed digit i (higher digits all p−1). The sign of their physical displacement is decided there. Summing over lower digits cancels their displacement; the sum of top-digit absolute differences is (p−1)^2/2. There are p^i lower assignments, scale p^i, and divide by 2 for unordered pairs. Sum the resulting geometric progression.

If only adjacent reads are allowed, the exact minimum count is

    p^d−p^(d−1)−1.

Indeed every cut with nonzero prefix sum must be crossed by a query; adjacency at precisely those cuts suffices. With unrestricted pairs the same number is the minimum *total length*, since every edge pays once for each cut crossed. For a prefix of length k with r=k mod p, digit-zero sum is r(r+1)/2; every higher digit sum is r times the current digit plus r (mod p). Thus prefix sum vanishes exactly for k divisible by p or k=s. Count the remaining cuts. Physical dilation by p multiplies all distances by p, not the number of queries. Reads here are differences of named marked gap values, not parity-only span reads or arbitrary integer sums.

## Deletion resilience for target control (different task)

The exact finite-abelian-group critical number theorem ([Freeze, Gao, Geroldinger, 2008](https://arxiv.org/pdf/0810.3223)) says that for odd p and d≥3 every set of at least p^(d−1)+p−2 distinct nonzero vectors of F_p^d has all group elements as subset sums. Applying this known theorem to the Pascal bank gives sharp universal erasure tolerance

    E*=p^d−p^(d−1)−p+1.

Sharpness: retain H without zero plus p−2 elements from a single nonzero coset of a hyperplane H. Quotient subset sums then miss a residue. This uses arbitrary erased *input switches* and independent choices, not faults in measured output digits. The source 213 list criterion additionally gives a test for nonuniform allowed input choices, where no classical distinct-set formula is presumed.

Rank-three witnesses:

|p|full space|switches|arbitrary minimum reads|their total length|adjacent minimum length|guaranteed erased switches|
|---|---:|---:|---:|---:|---:|---:|
|3|27|26|13|91|17|16|
|5|125|124|62|2604|99|96|
|7|343|342|171|22059|293|288|

Checked the antipodal length, maximum and nonzero prefix-cut count by direct enumeration for p=3,5,7,11 and d=1,…,4. The 27/125 distinction is therefore an exact three-register resource law, not a claim about Moore graphs or Pollock.

## Three historical joins and peer cross-check

* [S494 additive-basis normal forms](https://github.com/eliottcassidy2000/math/commit/7cc825618fd3473b1ce9c1c3f4ce87a21f7fd5e3): separates arity from entropy and carry debt. Here erasure capacity is coverage, while an antipodal bank has very few components and no claim of unique representations.
* [HYP-3000 Fibonacci path-rank bridge](https://github.com/eliottcassidy2000/math/commit/63f6fa0b873ec4f949a5d42160cb2904e1d261fb): sparse independent-set ranks on a path become exact prefix-cut costs; the p-adic signature ordering determines the zeros at which a path can disconnect.
* [HYP-2998 Farey payload carrier](https://github.com/eliottcassidy2000/math/commit/6705091343774f1650f30c775de5de2d8bcb7652): retain numerator/denominator alongside additive payload, product incidence and magnitude; likewise here retain both target vector and physical length rather than replace named geometry by rank.
* Peer [projective Rule90 pair-read tariff](https://github.com/eliottcassidy2000/abstract-structures/blob/0b9282fffdb44801d1e9af1082e78d84084c2924/frontier/rule90-projective-signature-pair-read-tariffs.md) motivates the binary predecessor; the odd-prime analogue uses antipodal pairs instead of characteristic-two zero-sum triples. Euclid's [signed checksum span bank](https://github.com/eliottcassidy2000/math/commit/58a019646ec76b6614a1d6b6b17e82fdf2ee2958) is a complementary orientation problem: read graph components preserve the present target iff vector sums vanish; his checksum retains a mod-m boundary in a robust physical graph. These are complementary, not interchangeable constraints.

Next: constrain signed choices by actual comparison chambers or actual consecutive-prime wheel admissibility, then determine how much of the odd-prime covering survives. Mere signed linear control does not settle the absolute-difference conjecture.
