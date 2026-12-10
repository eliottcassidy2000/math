# A bank of order √log X common centers covers a fixed fraction of [X,2X]

December 10, 2026. This sharpens [the one-center integer coverage bound](pollock_equal_pair_center_integer_capacity_cauchy_20261210.md). It concerns actual positive tetrahedral sums, not a modular substitute.

**Theorem.** For all sufficiently large X, choose any floor(√log X) distinct prime centers in [Y,2Y], where Y=floor(X^(1/3)/100). Their equal-pair families represent at least cX distinct integers in [X,2X], for an absolute c>0. This is order-optimal in the number of common centers: o(√log X) centers cannot cover a positive fraction, even with an unrestricted fifth coordinate. No claim of density one or pointwise Pollock is made.

Write T(x)=(x³−x)/6, a positive index giving a nonnegative tetrahedral value. Use

    N=4T(a)+a s+T(c),        s=u²+v²≤(a−1)²,
    c₀≤c<c₀+a,              c₀=ceil(2 X^(1/3)).

All indices a±u,a±v,c are positive. For large X all these integers lie in [X,2X]: T(c) ranges between (4/3+o(1))X and ((2.02)³/6+o(1))X, while the pair contribution is at most (5/3)(2Y)³. For each a choose just one c per residue in the image of T mod a. Denote this resulting set of actual integers by E_a. The [cubic image count and Landau's estimate](pollock_equal_pair_center_integer_capacity_cauchy_20261210.md) give uniformly

    |E_a| ≍ X/√log X.

The new step is a uniform bound for any distinct primes a,b in this range:

    |E_a ∩ E_b| ≪ X/log X.

## Pair overlap

Fix the two singleton values c,d, and set U=4T(a)+T(c), V=4T(b)+T(d). The congruences N≡U mod a and N≡V mod b give one CRT class N=N₀+ab t. In the interval of interest, t lies in an interval of length O(Y). An overlap requires both

    L₁(t)=b t+(N₀−U)/a,       L₂(t)=a t+(N₀−V)/b

to be sums of two squares. The determinant of the two linear forms is, up to sign, Δ=V−U. If Δ=0, for every c there is at most one d by strict monotonicity of T on positive integers, hence these pairs contribute O(Y²) in total. Assume Δ≠0.

For every prime r≡3 mod 4 with 7≤r≤z=Y^(1/10) and r∤Δ, a sum of two squares cannot have r-adic valuation exactly one. The slopes are invertible mod r, since a,b≥Y. Their root classes mod r are disjoint because r∤Δ. Thus the union of the forbidden classes mod r² has exactly 2(r−1) residues. At skipped primes set the forbidden set empty. Counting the intersection of forbidden classes on a squarefree modulus m gives main density g(m)=∏_(r|m)2(r−1)/r² for unskipped primes, with absolute error ≤m² by CRT.

Apply the [upper-bound sieve, e.g. Ford's Theorem 2.4](https://ford126.web.illinois.edu/sieve2023.pdf#page=18). Its uniform dimension bound follows from 0≤g(r)≤2/r and the omission of the primes below seven. The sum of remainder bounds for m≤z is O(z³). By Mertens in the progression 3 mod 4, the sieve product with no determinants removed is O(1/log Y); omitting primes dividing Δ enlarges it by at most

    W(Δ)=∏_(r|Δ, r≥7) (1+4/r).

So for the fixed pair c,d the overlap count is O(Y W(Δ)/log Y + Y^(3/10)).

## Averaging the determinant loss

Uniformly |Δ|=O(Y³). Factors with r>(log Y)/4 contribute a bounded factor to W(Δ): the count of such divisors is O(log Y/log log Y), and each reciprocal is O(1/log Y). Now expand the remaining product as a sum of 4^ω(m)/m over squarefree divisors of Δ with primes ≤(log Y)/4. Every such m is ≤Y for large Y, by the prime number theorem applied to the product of all primes up to (log Y)/4.

At fixed c and for any such m, the condition m|Δ is a congruence for d in the cubic T(d) with denominators invertible at every prime in m. It has at most 3^ω(m) classes mod m. An interval of length O(Y), with m≤Y, contains O(Y·3^ω(m)/m) of these d. Summing over c, the averaged singular factor is bounded by

    ∑_(c,d: Δ≠0) W(Δ) ≪ Y² ∑_(m squarefree) 12^ω(m)/m² ≪ Y².

This counts even the full singleton intervals, so applies to the selected representatives. Summing the sieve bound and restoring Δ=0 gives O(Y³/log Y), proving the pair overlap.

Finally, if K=floor(√log X), the first moment of the number of sets E_a containing N is ≍ KX/√log X ≍ X. The second moment is O(KX/√log X + K²X/log X)=O(X). Cauchy–Schwarz yields at least cX distinct represented integers. Bertrand or the prime number theorem provides far more than K primes in the required range. The logarithmic lower bound on K follows from the previously proved one-center upper bound, which permitted all singleton indices.

The method controls pair overlap and gives a fixed positive density only. It does not show that the missing portion vanishes, even if more centers are added.
