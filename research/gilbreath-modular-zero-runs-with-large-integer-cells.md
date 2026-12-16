# Modular zero runs can consist almost entirely of large integers

Fix 7/12<τ<1, 0<δ<1/2, and 0<η<1. For all sufficiently large X, put L=log X. **For every integer 2≤M≤L^(1/2−δ)** there is a block of N=floor(c log L) actual consecutive primes inside [X,X+X^τ], with span at most sqrt(L)+O(1), such that:

- All half-gap absolute-difference cells of this block, at every available depth, are zero mod M.
- At every depth 0≤d≤floor(N/2), **more than 1−η of the cells are at least M floor(L^(δ/4))** as nonnegative integers.

Here c>0 depends only on τ, δ, η. The assertion is per modulus, with a possibly different block for each. In particular the witnesses can be overwhelmingly large rather than exactly zero. This is an interior result, not a statement about the anchored Gilbreath apex.

The analytic input is the [archived short-interval progression estimate](https://github.com/eliottcassidy2000/math/blob/2381e42e2f71b683aeb1812aac637b24e9131f96/research/gilbreath-growing-depth-local-gcd.md#1-a-short-interval-estimate-for-the-sieve) and [Maynard's consecutive clause, Theorem 3.1](https://compositio.nl/Content/prize2018_maynard.pdf#page=4). The modular template is from [Weil's growing-modulus run construction](https://github.com/eliottcassidy2000/math/blob/33b398c93bff38bfb6b9bed6ff975c76c696e580/research/weil-gilbreath-growing-modulus-short-cluster-zero-runs.md). The new step is to harden the whole candidate bank against many *small integer* cells in any surviving subset before applying the prime sieve.

## An admissible bank with no small-cell-heavy subset

Choose a=min(1/20,ηδ/100), k=floor(L^a), and let the pool be the primes ell in (k,sqrt(L)/(2M)]. Write P for its cardinality. Uniformly in M, the upper endpoint is at least L^δ/2, so P≥L^(3δ/4) for large X, by the prime number theorem and a<3δ/4. Every k-subset gives admissible offsets 2M ell: at a prime s≤k the offsets are all zero if s divides 2M, and all nonzero otherwise since each ell exceeds k. At s>k cardinality suffices. The offsets lie below sqrt(L).

Let N=floor(c log L) and B=floor(L^(δ/4)). For a sorted N-subset ell_1<...<ell_N consider the integer differences D^d of its consecutive gaps ell_(i+1)−ell_i. At depth d there are n_d=N−1−d cells. Declare the row bad if at least R_d=ceil(η n_d) cells are <B.

For any specified R_d small cells, scan the labels from left to right. Each marked cell uses a different *last label*. With the previous labels fixed, its final gap is folded d times by maps x↦|x−a| whose other inputs are already known. Each output has at most 2^d inverse last gaps. Thus that last label has at most B·2^d choices, while an unmarked label has at most P choices. The number of bad N-subsets for the depth is bounded by
```
    binomial(n_d,R_d) P^(N−R_d) (B 2^d)^R_d.
```
This is a count of choices, not a probability independence claim about neighboring cells.

In a uniform k-subset of the pool the expected number of bad N-subsets, summed over 0≤d≤N/2, is at most
```
    N · 2^N · k^N · max_d (B 2^d / P)^R_d.
```
Here the probability of including one fixed N-subset is at most (k/P)^N. Take c small enough that 2^(N/2)≤L^(δ/4). Since n_d≥N/3 eventually, the last power is at most L^(−ηδN/12). With a≤ηδ/100 the expectation tends to zero. Hence there is a k-bank whose **every** N-subset avoids bad rows at all these depths.

## Pass the whole bank to the consecutive sieve

The short-interval lemma works for k=floor(L^a) with any fixed 0<a≤1/20. In its proof the progression error is exp(−c_τ L^(1/4)), still beating L^(−100k²); all shift-length and sieve-size bounds only become easier. The surviving count in Maynard's theorem is ≫_τ log k, so take c smaller if needed to get at least N consecutive prime survivors. Their first N are still consecutive in the full prime sequence, and their offsets are an N-subset of the selected bank.

Their half-gaps are exactly M times consecutive ell-gaps. The map D is positively homogeneous, so every cell is a multiple of M, and the inequalities on the integer template transfer after multiplying by M. This proves both assertions. It shows why a small-span sieve and a modular zero test alone cannot identify an actual low-height basin.
