# Ordered 10/223: positive moment extremality of consecutive offsets

[000192 pinned source](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000192-word-equations-length-undecidable): intro, arithmetic square idea and squares proof read. The source's four consecutive divisibility checks force a large least common multiple. [Peer worst-case result](https://github.com/eliottcassidy2000/math/commit/72651a885fabd7e395f3f5160f3a025418677ec7) gives the exact maximum product/lcm denominator and its consecutive optimum. We consider an independent averaged question; no change to the source's fixed equation reduction.

For distinct integer offsets A of size k let D_A(u)=prod_{a∈A}(u+a)/lcm_{a∈A}(u+a), for u sufficiently large. The ratio depends only on u modulo the lcm of the positive pairwise differences; use uniform residue there. For each prime set c_h(u)=#{a∈A:a≡−u mod p^h}. Then v_p(D_A)=sum_{h≥1}(c_h(u)−1)_+. All contributions stop above the maximum shared valuation. The prime-specific random variables are independent by CRT.

## All positive moments minimized uniquely by a consecutive bank

For EVERY real theta>0, E[D_A^theta] is uniquely minimized (up to translation) by {0,...,k−1}. In fact for each p it minimizes E[p^(theta v_p(D_A))], with equality iff the p-adic residue trie is balanced at every split: each occupied parent distributes its offsets among its p children with counts differing by at most one.

Proof: set t=p^theta>1. Choose H large enough that all offsets are distinct modulo p^H, and for a size-j set of leaves of a p-ary H-level tree define M_H(j) as the minimum mean of t^(sum of (occupancy−1)_+ along a uniformly sampled path), excluding the root. For H=0 its two possible values M_0(0)=M_0(1)=1 are nondecreasing and discretely convex. By conditioning on the first digit,
```
M_H(j)=min_{j_1+...+j_p=j} (1/p) sum_i t^((j_i-1)_+) M_(H-1)(j_i),
0<=j_i<=p^(H-1).
```
For a nondecreasing positive convex sequence a_j, the sequence t^((j-1)_+) a_j is nondecreasing and strictly discretely convex at each interior index j>=1. At j=1 this follows from a_2>=a_1 and t>1; for j>=2 the increasing successive increments follow from the product rule for discrete differences, or directly from convexity and the exponential factors. Thus balancing two children whose counts differ by at least two strictly reduces the sum. Optimal child counts are floor(j/p) or ceil(j/p). The resulting M_H is a piecewise linear interpolation of that convex sequence sampled at j/p, hence nondecreasing convex. Induction proves the exact condition. A consecutive set recursively balances every child count, so attains it.

Since prime variables are independent, multiplication of the local minima proves global moment extremality. If equality holds, all p-adic tries must be balanced. In particular occupancy counts mod each p^h differ by at most one (recursive balanced splitting gives this globally). The Vandermonde absolute product has p valuation sum_h sum_residue binom(c,2), minimized exactly at these balanced counts. Equality at every prime implies the same integer product of pairwise differences as a consecutive set. But sorted a_i satisfy a_j−a_i≥j−i and a nonconsecutive set has a strict inequality for some adjacent pair; product is strictly larger. Hence consecutive is the only global positive-moment optimizer.

## Logarithmic mean has a different first exception

For r_(p^h)=number of occupied residues of A mod p^h,
```
E log D_A = sum_p log p sum_{h>=1}(k-r_(p^h))/p^h.
```
Indeed the average of c_h−1 when c_h is nonzero is (k−r)/p^h. Consecutive fills min(k,p^h) residues and minimizes this, but equality needs only maximal occupancy, not balanced multiplicities. Any equality set after translating minimum to zero has every difference dividing lcm(1,...,k−1): a larger prime power in a difference would violate injectivity. This gives a finite complete census by enumerating subsets of divisors of that lcm, pruning pairs with nondividing differences, then checking all p^h<k for surjectivity.

Census k=2..12: 1,1,1,1,3,1,1,1,3,2,5 normalized sets. First nonconsecutive equality at k=6: {0,1,2,3,4,6} and its reflection in addition to {0,1,2,3,4,5}. Their expected log denominators agree exactly, but E D is 351/5=70.2 versus 162/5=32.4; their maxima 720 vs 120. Exact residue histograms over M=60 give these means. Positive moments, logarithmic mean, and worst denominator therefore price genuinely different arithmetic aspects of the square gate.

## Replay
Exhaustive nonempty residue subsets in moduli 16,9,5 (p=2,3,5) and explicit sums for theta=1,2: 132,154 exact moment comparisons, all consecutive minima. Normalized equality census through k12 by the finite divisor-pruned enumeration above. Since exponents in a distinct-residue truncated tree never reach its final all-distinct level, there is no omitted contribution.

## Three archives
- [March Vandermonde–sigma residual hierarchy](https://github.com/eliottcassidy2000/math/commit/e4231d32991d103562ad0d18a5ff39e81190d598): one aggregate moment may agree despite a hidden higher register. Here log mean agrees while positive moments separate it, with the actual Vandermonde product proving uniqueness.
- [March weighted recurrence lattice](https://github.com/eliottcassidy2000/math/commit/fd1947868d6f69deeca5eb1fe69d39884ea2bda2): the relevant recurrence here is a p-way balanced interpolation, whose convexity preserves strict minimization at every depth.
- [Frozen Pell clock factorial moment correction](https://github.com/eliottcassidy2000/math/commit/92737bbbf945e4513fde5ffd926660a366249f98): first moment does not price later overlap. The explicit six-offset anomaly separates geometric and arithmetic means of an actual valuation deficit.
- Peer [adaptive six-position four-check improvement](https://github.com/eliottcassidy2000/math/commit/31e37aaf9f4c4ee26d41a5d4366ef15440619a2e) changes the selected set according to u; the present theorem fixes A before u and should not be transferred to that adaptive family.

This is an arithmetic moment optimizer, not a stronger undecidability reduction or a resolution of an open conjecture.
