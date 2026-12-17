# Every fixed dyadic last lane has unbounded odd right-edge charge

The [true-prefix divergence theorem](https://github.com/eliottcassidy2000/math/blob/7860fadcb3221dc18d14f52fc2439b936651ba24/research/gilbreath-prime2-right-edge-odd-budget-diverges-unconditionally.md) uses Maynard's positive-density monochromatic strings to exclude bounded Pascal sparsity. It survives decimation, and then isolates one exact lane.

**Theorem.** Fix a power of two P and a pair of nonnegative integers T,K. There is a finite true-prime prefix such that in every longer increasing odd-integer continuation, at least K half-gap right-edge entries at depths j≥T with **j≡P−1 mod P** are odd. The same prefix works for every residue of the endpoint modulo P. In particular this is an unbounded lower bound in the named lane itself, not charge that could be reassigned to other low addresses.

## Proof

Let a_i be the normalized odd-prime residue (p_i−1)/2 mod 2, indexed from p_0=3. For each s in [0,P−1], the decimated word a_(s+Pq) still has positive lower density of constant runs of each length L and each of the two bit values. Indeed apply [Maynard's Theorem 3.3](https://arxiv.org/html/1405.2593) to length PL constant strings on the original prime word. From a start t, take the first index t'≥t with t'≡s mod P. Its next L−1 decimated points fit inside the original string, and at most P original starts map to one t'. Passing from original indices to decimated indices preserves a positive lower density.

Given any continuation endpoint n, choose s≡n mod P and write n=s+PH. Let d_j be the source-point right-edge parities (so c_j=d_(j+1) for the half-gap edge). For each known decimated site a_(s+Pq), Pascal inversion and Lucas give
```
a_(s+Pq) = Σ_(v≥0) d_(Pv) binom(H−q,v)   mod 2.
```
Every atom whose index is not a multiple of P disappears: the low digit of n−(s+Pq) is identically zero. There is no carry or borrowed lane. This is exactly the reversed Pascal representation of the decimated word with coefficients d_(Pv). Apply the sparse-Pascal/periodic-approximation theorem to each of the P decimated actual words, which meet its sole density hypothesis. Each s gives a finite obstruction prefix to any fixed bound on the number of nonzero d_(Pv); take their maximum and account for the finitely many v before the desired cutoff. Since the source-point index is j+1, the result is exactly the half-gap lane P−1.

A useful distinction: this method does **not** imply that the odd charge diverges in all other lanes. Projecting a nonzero low Lucas index out of the source word takes an even-weight difference, so constant prime strings disappear, and the arithmetic contradiction used here is no longer available. The [all-lane finite coefficient certificate](https://github.com/eliottcassidy2000/math/blob/c1fa34fec3da903538334d599bd8a1919df8295f/research/gilbreath-prime2-named-high-low-pascal-support-4096.md) and the present theorem are complementary. This is a permanent lower fence at any fixed depth and height, not a bound on growing depths, next gaps or the actual conjecture.

The [Pascal cyclic-cover atlas](https://github.com/eliottcassidy2000/math/blob/2cdd5c12c4a3ae197c72744e195b34c15edc4879/research/gilbreath-prime-radix-lucas-cyclic-cover-quantization.md) motivates discarding all other lanes only after an aligned projection. The [guarded Fibonacci address](https://github.com/eliottcassidy2000/math/commit/e902889af448c3e84dd6b3887a47cc4b0d78702b) motivates retaining the exact separator residue, and the [first-crossing Collatz chart](https://github.com/eliottcassidy2000/math/commit/a579ec3cc517e62d9434e9a25160ad2f9de0dbdf) motivates using the same endpoint mark at every scale.
