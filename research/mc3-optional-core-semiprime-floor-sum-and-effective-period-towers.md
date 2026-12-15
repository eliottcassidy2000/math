# Exact optional-core counts beyond one prime chain

The [common-core reduction](https://github.com/eliottcassidy2000/math/blob/f7117c33d4b0270859036a5993062ce1e6c75d1e/research/mc3-composite-common-core-antichain-division-and-factorization-count-gap.md) and [ambiguity classification](https://github.com/eliottcassidy2000/math/blob/b9a6b08cac2e6a6fd28d71b58c299f2de1d9e58b/research/mc3-common-core-ambiguity-up-coup-and-bounded-support.md) reduce each canonical MC3 antichain group to partitions of a binary budget M into the divisors of an optional core. This gives two exact counting lanes beyond the prime-power theorem: a binary-polynomial semiprime formula and a two-direction tower whose cost is polynomial in only the *short transverse period*, not the full core or budget. In the semiprime result the two factors are given.

## A squarefree semiprime is a cubic on one residue class

For optional core pq with distinct primes p,q, write M=Lpq+r with 0≤r<pq. Define
```
G(r)=Σ_(j=0)^floor(r/q) (1+floor((r-qj)/p)),
A(r)=r+p−(q+1)(p−1)/2.
```
Then the exact number of quotients in the group, i.e. partitions using 1,p,q,pq, is
```
F(M) = (L+1)G(r) + A(r)L(L+1)/2 + pq·L(L+1)(L+2)/6.
```
Compute G(r) in Euclidean time rather than scanning r/q summands. Reverse the order to get one standard floor sum S(n,m,a,b)=Σ_(0≤i<n) floor((ai+b)/m). Divide out the quotients of a and b by m. For 0<a<m and 0≤b<m, let y=floor((a(n−1)+b)/m); then counting the same lattice points horizontally gives S=n y−S(y,a,m,m−b+a−1). Handle n=0 or a=0 directly. The next normalized slope is m mod a, so the loop follows Euclid. All step counts and intermediate bit lengths are polynomial in the binary input.

For the cubic formula, G(r+h pq) counts partitions using 1,p,q. Split the q-coin multiplicity into full blocks of p plus one terminal partial block. Relative to G(r), the full block indexed by u contributes u pq+A(r): the p residues r−qj mod p, 0≤j<p, form a permutation, so the sum of their remainders is p(p−1)/2. Thus G(r+h pq)=G(r)+h A(r)+pq·h(h+1)/2. Sum in h from 0 to L, which is exactly the allowance for the pq-coin. The polynomial formulas matched 29458 direct count checks, including coprime composite pairs in the same four-denomination identity.

This also gives **binary rank and unrank** with the factors supplied. Start with the largest denomination pq. The number of partitions with at least j copies is F(M−jpq), so binary search selects the branch. Remove pq and use G at the lower target. Repeat for the larger of p,q using G, for the remaining two-coin family use floor(N/p)+1 (or q), and then the ones are forced. This is not an assumption that an unordered family of four weights is a divisibility chain. Conditional on factorization access it gives exact semiprime counting and search, consistent with the [least-factor lower bound for arbitrary optional cores](https://github.com/eliottcassidy2000/math/blob/f7117c33d4b0270859036a5993062ce1e6c75d1e/research/mc3-composite-common-core-antichain-division-and-factorization-count-gap.md).

## Arbitrarily many layers, one effective transverse period

Let D be a positive integer, 1=w₀|w₁|⋯|w_b with successive ratios q_j>1, and let E_i be a nonempty subset of divisors of D for every layer i. Count partitions into denominations e w_i, e in E_i. Assume gcd(D,w_b)=1, so the denominations from different layers do not coincide. A group with optional core D q^b and gcd(D,q)=1 is the case E_i=all divisors of D and w_i=q^i. The algorithm is polynomial in D, b, log(M+2), and the input bit lengths; there is **no factor w_b or M in the operation count**. In a two-prime core p^a q^b, choose the smaller prime-power block as D. This is parameter dependence on that actual integer, not its bit length; the semiprime formula above bypasses it when both exponents are one.

For a single layer let A_i(n) count partitions using E_i. Since each e divides D,
```
∏_(e in E_i) (1−x^e)^(-1) = P_i(x)/(1−x^D)^|E_i|,
deg P_i < D·|E_i|.
```
Thus for each residue r mod D, A_i(r+Du) is exactly a polynomial in u≥0 of degree at most |E_i|−1. To see that no early exceptions occur, expand the numerator coefficients at r+D j; here 0≤j≤|E_i|−1, and the binomial polynomial binom(u−j+|E_i|−1,|E_i|−1) vanishes at all integers 0≤u<j. Compute the polynomial's binomial-basis coefficients by forward differences of its first |E_i| values, all obtainable by ordinary coin DP up to D·|E_i|. Later evaluations outside the physical nonnegative range are **polynomial extensions**, not negative-target coin counts.

After fixing the first layer count, partitioning the remainder by the next ratio q gives the recursion
```
F_i(n)=Σ_(k=0)^floor(n/q) A_i(n−qk) F_(i+1)(k).
```
Here F_(i+1) uses the remaining denominations rescaled by their first w, and q is that step's ratio. For a fixed target M start by replacing F_0(M) with a weighted sum of F_1(k), k≤floor(M/q), weight A_0(M−qk). It is polynomial on each residue rail mod D. The critical invariant is that the weight stays a polynomial on those **same rails**, even when q changes.

Indeed, for a general weighted sum of F_i(k) over k≤N with weight W(k), substitution and exchanging finite sums produce the new weight at ℓ
```
W_new(ℓ)=Σ_(qℓ≤k≤N) W(k) A_i(k−qℓ).
```
Fix ℓ=x+D u and split k by r modulo D. Write k=r+D v, and write r−qx=a+Dβ with 0≤a<D. On this rail, the summand is W_r(v) A_(i,a)(v−q u+β), and bounds are
```
q u−β ≤ v ≤ floor((N−r)/D).
```
For physical ℓ≤floor(N/q), an empty rail is exactly the case lower bound = upper bound+1. Take a polynomial antiderivative for finite sums in v, by replacing binom(v,j) with binom(v+1,j+1) for sums from zero. It evaluates the interval at its endpoints, handles the adjacent empty interval exactly, and proves that W_new on this ℓ rail is polynomial of degree at most deg(W)+|E_i|. Reconstruct via forward differences: sampled ℓ may lie beyond the physical N but the polynomial extension formula is valid at the sample. Replace N by floor(N/q). At the last layer sum W(k)A_b(k) the same way, with a fixed endpoint per rail.

There are polynomially many computations: D output rails times D input rails per layer and polynomial degree bounded by Σ_i |E_i|. Binomial bases and finite-difference samples at integers can use exact integers even for negative evaluation arguments, by the generalized integer-valued binomial polynomials. During interpolation, each coefficient is bounded by a polynomial number of sums/products of previously stored coefficients times binomial values at arguments of bit length polynomial in M's bit length, total degree and the ratio lengths. Equivalently each weighted-step matrix has polynomial bit length using the displayed bounds, so a product of b such matrices does as well. The tower recursion matched 528 direct examples including mixed ratios and composite transverse cores.

Descending-layer unranking follows by the same tail-count query: subtract j copies of the currently largest remaining denomination, then count at the smaller target. Removing it modifies the final E_i, and removing the last coin of a layer drops that layer. The family is stable under this process, so binary search yields exact indices and uniform samples with the already proved count. This is not a general binary-polynomial algorithm for all factored composite cores. In particular an arbitrary large transverse prime-power block may still impose a large period. The point is that two marked directions can be handled without paying the product of their scales, when one remains controllable.
