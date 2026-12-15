# Exact integral point observability on a supplied cyclic Fourier chart

[Euler's source comparison](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6228279870c0761f81d35242af7377e3027a5215/sources/project11-truncated-point-versus-cyclotomic-overlap.md) distinguishes point congruence from an integral cyclotomic overlap. Here is the full information available from the integer-root points of the actual cyclic coefficient ring, rather than from maps out of its mod-p seam. Even **all** such points miss the entire truncated Fourier ghost. The part they do see has an exact elementary-divisor formula and an optimal read bank.

Put R=(Z/p^n)[T]/(T^(p^a)−1), a,n≥1, N=p^a. A point means a unital evaluation T↦t with t an integer residue root of t^N=1 mod p^n. Use the degree-<N canonical polynomial representative. For odd p these roots are t∈1+p^s Z_p modulo p^n, s=max(1,n−a). Indeed t≡1 mod p; for a nontrivial lift, binomial expansion multiplies v_p(t−1) by adding one under each p-th power. For p=2 the roots instead occupy t∈{+1,−1}+2^s Z_2, s=max(2,n−a). For each odd representative choose the sign giving v₂(t−sign)≥2; its first squaring pays the complementary factor of valuation one and each further squaring pays one. This includes all odd roots at the shallow end, where the indicated two balls represent every odd residue.

## Sharp point budget by a monic Newton basis

For odd p choose nodes α_i=1+p^s i, i≥0. For p=2 choose alternating nodes α_(2i)=1+2^s i, α_(2i+1)=−1+2^s i. For j<N put P_j(T)=∏_(i<j)(T−α_i). The P_j are monic triangular and hence a basis over Z/p^n. Define
```
odd p:     w_j = sj+v_p(j!).
p=2:       w_(2i+ε) = (s+1)i+v₂(i!)+ε,   ε∈{0,1}.
```
For any admissible t, P_j(t) is divisible by p^w_j (integral representatives have the same reduction), and v_p(P_j(α_j))=w_j. On one ball, use ∏_(i<j)(u−i)=j! binom(u,j), which is divisible by j! and attains it at u=j. Across the two dyadic balls every difference contributes exactly one factor of two. For j=2i both balls have i previous nodes and the minimum exponent is (s+1)i+v₂(i!). For j=2i+1 the branch with i old nodes has one extra cross factor; the other branch has bigger valuation by s−1+v₂(i+1). The stated alternating next node always realizes the minimum.

Writing F=Σ c_j P_j gives the exact kernel of all integer-root evaluations:
```
p^w_j c_j = 0 mod p^n  for every j with w_j<n.
point-visible quotient = ⊕_(j<N, w_j<n) Z/p^(n−w_j).
```
For sufficiency use the divisibility everywhere. For necessity evaluate at the ordered chosen nodes α_0,α_1,…: its Newton matrix is triangular, and each nonzero diagonal after p^w_j is a unit. Inductively each evaluated value recovers c_j mod p^(n−w_j). There are exactly k=#{j<N:w_j<n} required point evaluations (and Σ_(j<k)(n−w_j) base-p digits of distinct point information). An injection of the point-visible quotient into k' copies of Z/p^n forces k'≥k on its p-torsion, a vector space of rank k. This lower bound also applies under adaptive node choice in the worst case: follow the zero-response transcript; its rows must already separate zero from every other visible class.

Examples: (p,a,n)=(3,2,3) takes nodes 1,4,7, with visible exponents 3,2,1. The dyadic (2,3,5) takes nodes 1,−1,5,3, with visible exponents 5,4,2,1. The point quotient is not the integral Fourier quotient. All formulas checked on 116 finite moduli, including complete root-set comparisons and 26,641 divisibility/minimum tests at the active basis orders.

## All point reads miss the entire matched Fourier ghost

Use the [full hidden basis](https://github.com/eliottcassidy2000/math/blob/7b6796382bf66a1a00d8022c0b560fbb92a4dd11/research/project11-cyclotomic-truncated-ghost-seam-and-repair.md). Its generators at level i are represented by
```
p^max(0,n−(a−i)) T^j ∏_(l>i) Φ_(p^l)(T),  0≤j<φ(p^i).
```
Every root point has t≡1 mod p (also at p=2). Every displayed cyclotomic factor evaluates to zero modulo p. Therefore the valuation of every point evaluation of a generator is at least max(0,n−(a−i))+(a−i)≥n. This invisibility in fact holds at all integer t≡1 mod p, even if they are not roots. The full ghost is in the kernel, including the constant coefficient of the top hidden row on its seam.

A related exact infinitesimal boundary: the *unscaled* point T=1+ε in (Z/p^n)[ε]/ε^M is an honest cyclic root iff M≤p^(a−n+1) when n≤a, and M≤1 otherwise. For 1≤j<p^a use v_p(binom(p^a,j))=a−v_p(j), from binom(p^a,j)=(p^a/j)binom(p^a−1,j−1), with the second factor a unit by Lucas; the term j=p^a also has valuation zero. When n≥2 these allowed jets still cannot detect the top hidden element η=p^(n−1)Φ_(p^a)(T): at 1+ε it equals p^(n−1)ε^((p−1)p^(a−1)) modulo p^n, an exponent beyond every allowed unscaled jet in that range. Its first distinguishing coefficient is the corresponding Hasse coefficient at precisely that order.

This is an obstruction in a supplied cyclic chart. The [exact precision of the original translated Witt cut](https://github.com/eliottcassidy2000/absolute-shtuka/blob/main/sources/heraclitus-project11-exact-marked-precision-converse-20261215.md) instead concerns the marked point and access to an entire translated polynomial subspace. It neither supplies ring evaluation of the given coefficient row nor a joint divided chart in M32461. The Newton basis prices observable integer-root evaluations, and the hidden divided Hasse row is a genuinely different input.
