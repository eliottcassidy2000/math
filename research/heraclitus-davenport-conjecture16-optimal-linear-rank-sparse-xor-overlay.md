# Linear-rank maximal refutations via good linear-size encoders and a sparse XOR overlay

2026-12-22. Improves [our near-linear intersecting tensor compiler](https://github.com/eliottcassidy2000/math/blob/3c00699dbc04b972ad53675e7012f2eebee42b3e/research/heraclitus-davenport-conjecture16-near-linear-rank-intersecting-tensor-compiler.md), and the seminar's additive multipoint O(m log²m) construction. The key is a different encoding method: turn ANY positive-distance linear-size binary encoder into an intersecting code with just a linear number of two-input XORs.

## Theorem (optimal order of growth)

For every m≥2 there is a sequence S in C4^d, with d=O(m), satisfying
```
|S|=3d+m, N0(S)=2^m,
all 2^m−1 nonempty zero sums minimal and mutually intersecting,
maximum disjoint packing = 1.
```
Moreover, the physical intersection of any two nonempty zero-sum subsets can have size at least c m for an absolute c>0. Thus the maximal refutation of the 2011 [Chang–Chen–Qu–Wang–Zhang Conjecture 16](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p133/pdf/) is available at LINEAR ambient rank and physical length. This settles the order of growth, not the optimal constant. The counterexample discovery remains attributed to Hardy and the XOR graft to Neményi.

## 1. Verified primary input: actual XOR-size encoders

Use [Linear Time Encodable Binary Code Achieving GV Bound with Linear Time Encodable Dual Achieving GV Bound, ITCS 2026, Theorem 2 and construction in §1.1/§2.2](https://drops.dagstuhl.de/storage/00lipics/lipics-vol362-itcs2026/html/LIPIcs.ITCS.2026.28/LIPIcs.ITCS.2026.28.html). It gives, for all sufficiently large even n, rate-one-half binary linear codes with fixed positive relative distance and an O(n)-size encoder. Critically its construction actually uses constant many coordinate-permutation/accumulation/derivative rounds, each accumulation or derivative using n−1 binary XORs, rather than just claiming linear-time nonlinear Boolean encoding. Choose any fixed distance δ strictly between zero and the guaranteed asymptotic distance. Thus for n=2m we obtain a linear injective encoder E:F2^m→F2^N with N=2m, every nonzero codeword weight≥δN, and at most C N two-input XOR gates for an absolute C (for fixed δ). The code construction is used as an existence theorem, not re-proved here; no cryptographic application is used. Smaller m can be handled by a finite exhaustive pair-XOR construction without changing the asymptotic bound. The [classical Spielman linear-size encoding construction](https://www.cs.yale.edu/homes/spielman/Research/ITsuperc.pdf) supplies a separate older positive-distance route.

## 2. Sparse two-position XOR overlay

For each independent uniformly sampled ordered pair of indices (i,j) in [N]^2 append the bit E_i(x)+E_j(x) (ignore i=j or retain zero). Consider any two nonzero messages x,y; write U,V for their codeword supports. If U∩V is empty, an overlay read is one for both whenever its two positions are drawn from U×V or V×U. Probability at least 2δ². With L=ceil(2m/δ²) reads, union bound over fewer than 4^m pairs gives failure probability at most 4^m exp(−2δ²L)<1. Pairs whose codewords already meet need no overlay. Hence there exists a fixed list of O(m) two-position XORs making the augmented linear code intersecting. Original encoder outputs are retained. Unlike directly choosing random dense linear functionals (which require Θ(m) gates per read without sharing), each overlay read has cost one actual XOR.

Stronger physical overlap guarantee: if |U∩V|≥δN/2 the original output bank already contributes that many common ones. Otherwise |U\V|,|V\U|≥δN/2, and a random overlay read hits both with probability≥δ²/2. Take L=ceil(64m/δ²). Its expectation is at least 32m; the standard binomial Chernoff lower-tail bound gives probability ≤exp(−4m) of falling below half its mean. Union bound over fewer than 4^m pairs gives a fixed overlay for which all pairs of the second type share at least 16m distinct appended reads. Repeated ordered pairs are allowed and are distinct physical gates. (Only repeated reads with constant zero are useless and can be omitted.) This shows every pair shares Ω(m) physical ones for fixed δ. In particular, deleting a small linear number of the observed output positions would not remove their intersection property; this is an observation property, not a claim arbitrary physical term deletions preserve the zero-sum equality.

## 3. Transfer, preserving actual indexed arithmetic subsets

Start with m independent four-copy generator atoms. Apply [Neményi's uniquely extending XOR graft](https://github.com/eliottcassidy2000/math/blob/31e9200d52bdbc0a1c159c7833a143ad8c94b746/research/nemenyi-davenport-conjecture16-xor-gadget-arbitrary-graph-maximal-refutation.md), built from Hardy's 14-term seed, to every actual XOR of the encoder and overlay circuit. Wires and permutations require no graft; XOR of identical input positions can be replaced by constant zero. If the strong overlap variant repeats a nontrivial pair, use a separate graft and output position each time. Distinct named primitive coordinates for every gate avoid any interference with previous equations.

For G gates this uses d=m+4G, 4m+12G=3d+m terms, all nonzero, and exactly 2^m indexed zero masks. Since every auxiliary bit is a binary linear form of the two input bits, the entire zero-family is a linear mask code. Every original code or overlay output occurs at a physical position, so its intersections imply the full family's intersections; they cannot be erased by the extra auxiliary slots. If one nonempty zero mask were properly contained in another, their XOR would be a nonempty zero mask disjoint from the first. Hence all nonempty zero masks are minimal.

By the actual XOR construction G=O(m), completing the theorem. D(C4^d)=3d+1 by the standard truncated group-algebra argument, and every order-two quotient drops D by two, so these sequences really attain the missing conjecture's equality. The next elementary argument establishes a matching order lower bound, without assuming a linear mask code or the compiler.

### A direct linear rank lower bound for maximal refutations

Any maximal refutation under consideration has no two disjoint nonempty zero sums. Take a minimal zero-sum subsequence T (length at most D(G)=3d+1), then its complement must be zero-sum-free, length at most D(G)−1=3d. Therefore |S|≤6d+1, and from |S|=3d+m obtain m≤3d+1. Thus d≥(m−1)/3 for ALL maximal refutations in C4^d, proving the optimal order Θ(m) without any assertion about exact leading constants.

## Three archive transfers

- [Simplex cap bank with exact linear clock size](https://github.com/eliottcassidy2000/math/commit/a8fd19f52374c040c4b3c9d3b45e4dca8ea9c581): compressing the carrier requires the actual inequalities, not just a small output menu. Here actual encoding gate count matters rather than the length of a dense matrix representation.
- [Two-dimensional Pareto seam tree](https://github.com/eliottcassidy2000/math/commit/b34c815312058d4b6260f6d15dc8ed1e482584f9): replaces quadratic pair data by a linear graph while preserving marked constraints. Here a sparse pair-XOR overlay replaces the complete graph of original message pairs, via code distance.
- [Gilbreath all-zero overlap distance transform](https://github.com/eliottcassidy2000/math/commit/7322651cb4d8a99018c298731d57c6c93650bc14): its genuine support versus uniform-reference distinction is load-bearing too. Here the random overlay estimate is for each fixed actual pair of codewords, followed by simultaneous union bound, not a random model of the arithmetic survivors.

No claim of discovery priority for the original disproof, no general conjecture about mixed polynomial Smith spectra, and no numbered Erdős problem settled by this construction.
