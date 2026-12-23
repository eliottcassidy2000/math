# Every positive even Hamiltonian difference is a single arc flip

Cycle 64/223, 000049 (source protocol excluded; manifest title only). The [four-read reversal cancellation](https://github.com/eliottcassidy2000/math/commit/1cd67a9876702f9ab5196fab434f189d9b9d809f) led to a more physical two-read chart: the tournaments differ in EXACTLY one arc, and the difference is an arbitrary even integer.

Take a transitive base on n≥1 sites 0,…,n−1, increasing arcs. Add apex v with v→i iff b_i=1. Add w with every base site pointing to w, and compare v→w against w→v. Let T+ have v→w (w then a global sink), T− the flipped arc. All paths without a v,w adjacency are unchanged. A changed path has contiguous pair vw or wv, and is determined by its base subset S before the pair (increasing), the complement after (increasing), and which pair orientation. When the after-set is nonempty with minimum j, the vw order cannot continue (w loses to each base site), while the wv order continues iff b_j=1. There are 2^(n−1−j) choices of after-set with minimum j, including all-base after-set. When the after-set is empty, wv is always possible and vw is possible unless b_(n−1)=1. Thus
                 H(T−)−H(T+) = Σ_(j=0..n−1) 2^(n−1−j)b_j + b_(n−1).
The coefficients are 2^(n−1),2^(n−2),…,2,2 for n≥2, and 2 for n=1. Divided by two they include powers of two from 1 to 2^(n−2), plus another 1. Their subset sums cover every integer 0…2^(n−1). Therefore for every q≥1 there are two ordinary tournaments on at most ceil(log₂ q)+3 sites differing in one arc, with H difference exactly 2q. This size is sharp WITHIN this specified transitive-base, two-apex architecture since its maximum possible difference is 2^n. It does not give H(T−)=2q+1: the one-apex baseline H(T+) varies, and the forbidden 7,21 issue cannot be erased by treating that baseline as one.

## Complementary apex contacts: exact perpendicular palindrome
Instead use w→i iff b_i=0, leaving the base fixed. Let T+ and T− again differ only at their connecting arc. In a partition before/after the adjacent root pair, with both sets nonempty and endpoints i=max(before),j=min(after), the difference between vw and wv admissibility is
(1−b_i)(1−b_j)−b_i b_j=1−b_i−b_j.
An empty side contributes 1−2b at the other endpoint. As the number of possible before subsets with max i is 2^i and possible after subsets with min i is 2^(n−1−i), summation gives exactly
Δ=H(T+)−H(T−)=2^n−Σ_i [2^i+2^(n−1−i)+1_(i=0)+1_(i=n−1)]b_i.
This is the full linear complement difference; separate path families containing the roots nonadjacently cancel automatically.

Take n=2k+2, let b_i=a_(i−1) for i=1,…,k, zero elsewhere; A=Σ a_j2^j is k-bit. Then
                      (2^n−Δ)/2 = A+2^k rev_k(A).
The exact one-arc difference reports a concatenation of a binary block and its perpendicular reversal, without a carry between them. Reducing modulo 2^k gives an exact read of A. Every even residue modulo 2^(k+1) occurs from this same-order pair, with the named arc as the only change. This is stronger physical coupling than two independently complemented one-apex boards.

Checked both formulas by independent literal Hamiltonian subset DP for every b at n=1,…,9 (1,022 cases per formula). The path-pair cancellation proof holds for all n. The next integer construction challenge is an actual selector that preserves this linear difference while contributing a controlled positive baseline; no such selector is assumed.

## Archive bridges
- [November deletion and flip increments](https://github.com/eliottcassidy2000/math/commit/1abbd516bee088e795ad55b1b735d0a8fc286f40): local path-count perturbations; this particular architecture gives an unbounded exact difference range.
- [Two-apex product hits one-apex holes](https://github.com/eliottcassidy2000/math/commit/70e644a2c4fe7dcaa0c0706007c44c3575c05085): two marked vertices carry more than one.
- [Shared twin sandwiches and marked rail](https://github.com/eliottcassidy2000/math/commit/7e65e29f6da905e3e31f3331fbb2780aee93410a): a common physical boundary preserves both opposed labels, as in the single flipped connecting arc.
The finite arithmetic chart is exact. It is a theorem about differences of Hamiltonian counts and does not claim that every odd scalar appears as one count.