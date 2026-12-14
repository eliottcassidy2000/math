# Erdős–Straus: a stretched-log failure bound by factor-product hyperedges

**Unconditional, prescribed growing bank.** For all sufficiently large X, at most
```
X exp(−(log X)^0.388)
```
primes p≤X, p≡1 mod 4, fail every named first denominator (p+q)/4 with q≡3 mod 4 prime and q≤(log X)^0.58. The certificate uses only products of distinct observed prime factors, so it also bounds misses of this explicit certificate. It does not prove [Erdős #242](https://www.erdosproblems.com/242) or improve an unrestricted exception theorem.

The [opposite-pair sieve](https://github.com/eliottcassidy2000/math/blob/92437db63bff3571aba255076fd7d9b25cbb140d/research/ramanujan_erdos242_growing_opposite_pair_occupancy_sieve_20261214.md) uses two buckets at a time. Keep the same CRT and multiplicative-Poisson comparison, but replace a pair by a d-element set of factor residues whose product is −1. An occupied hyperedge gives a divisor opposite to 1 and immediately certifies the named row.

## Parameters and the same comparison

Let L=log log X, take
```
β=0.58, β'=0.578, ρ=0.001, h=1−β−ρ=0.419,
c=0.27, d=floor(c L).
```
Use only ports q≡3 mod 4 in ((log X)^β', (log X)^β]. There are k=(log X)^(β+o(1)) such ports. Set J=ceil(100 k L), w=exp((log X)^ρ), z=X^(1/(100J)). Discard p≤√X. On each auxiliary prime ℓ in (w,z], mark each q for which p≡−q mod ℓ. Each ℓ has at most one mark; ℓ>w exceeds all port differences.

The exact-pattern Bonferroni argument in the pair sieve still applies: its CRT remainder uses (2kz)^(3J+1)/X=X^(−0.97+o(1)), since J log k=o(log X); the truncated and large-count tails are exp(−Ω(kL)). The independent categorical comparison is then upper bounded multiplicatively by the independent Poisson model with rates 1/(ℓ−k) before conditioning, at cost exp(O(k²/w))=1+o(1). No independence of actual prime factors in a growing bank is asserted.

Write n=q−1. For every nonzero residue a modulo q the resulting bucket is occupied independently, with probability
```
p_a = (h+o(1)) L/n
```
uniformly in q,a. Indeed log log z=(1−β+o(1))L, log log w=ρL, and q≤(log w)^(β/ρ), a fixed power. Apply [Siegel–Walfisz](https://doi.org/10.1007/BF01218882) and partial summation with fixed constants. The mean is o(1), so occupancy and mean agree relatively.

## Expected occupied sets and controlled overlap

A q-edge is a d-element subset of distinct nonzero classes with product −1. Its occupation gives d distinct prime factors of the denominator and hence a divisor congruent to −1. There are
```
(1+O(d²/n)) n^(d−1)/d!
```
edges: choose the first d−1 ordered entries freely and the final one is determined. Repeated entries among the first d−1 lose O(d² n^(d−2)) choices. If the final entry repeats an earlier one, fixing the other d−2 entries gives a square equation with at most two solutions, losing another O(d n^(d−2)). Thus the expected number of occupied edges in the port is
```
μ_q = exp((γ+o(1))L)/n,
γ = c (1+log(h/c)) = 0.3886512194… .
```
The o(1) is uniform; Stirling accounts for the factorial and the growing degree.

After conditioning on occupation of a particular edge A, a distinct overlapping edge B has u=|B\A| with 1≤u≤d−1. Pick its shared vertices in binom(d,u) ways and order its u new vertices. The last new vertex is determined, so there are at most n^(u−1)/u! completions for each choice of overlap, since every valid complement has u! orderings. Its conditional occupation probability is at most ((h+o(1))L/n)^u. Summing gives
```
sum_(B≠A, B∩A≠∅) Pr(B occupied | A occupied)
≤ (1/n) sum_(u=1)^(d−1) binom(d,u) ((h+o(1))L)^u/u!
≤ (2^d/n) ((h+o(1))L)^d/d!
= exp((γ+c log 2+o(1))L)/n .
```
The penultimate inequality uses d<hL, so the factorial-normalized powers increase through degree d. Now γ+c log 2=0.5758009582…<β', making the bound o(1), uniformly. Therefore the ordered overlap sum Δ in the independent-bucket model satisfies Δ=o(μ_q). The [Janson inequality](https://www.math.cmu.edu/users/math/af1p/Teaching/RandomGraphs/Undergraduate/BOOK.pdf) gives absence probability at most exp(−μ_q+Δ/2)=exp(−(1−o(1))μ_q).

The buckets of distinct ports are independent before conditioning. Multiply those bounds and apply [Mertens in the progression 3 modulo 4](https://people.math.carleton.ca/~williams/papers/pdf/057.pdf): the sum of 1/(q−1) over this port interval tends to (1/2)log(β/β')>0. The Poisson-model negative log probability is at least exp((γ+o(1))L). The conditioning factor, the discarded small inputs and the CRT and Bonferroni errors are negligible relative to the stated upper bound since γ<β and 0.388<γ. This proves the claim. A cutoff given by (log p)^0.58 follows by using (log √X)^0.58 for all p>√X; the same exponent calculations apply.

The reusable feature is that a forbidden residue product determines the *last* completion of an overlap. That grants a 1/n factor even when the number of factor slots grows like L. The CRT side uses [competitive auxiliary probe hits](https://github.com/eliottcassidy2000/math/commit/12598cc3d3e7e990d8c8b6a52a6956e38d3aa7fd); the overlap side uses the whole hyperedge rather than an assumed independence between candidate products. For fixed d the same argument gives an exponent of order L^d log L already at the smaller window of the pair sieve; allowing d to grow gives the stretched-log exponent above.
