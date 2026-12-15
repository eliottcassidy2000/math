# First returns give the exact mean rank defect at every fold depth

The [uniform sign chamber count](./nemenyi_gilbreath_threshold_uniform_chamber_exact_counts_20261215.md) gives two-edge collision probabilities and the mean through depth three. The [dyadic channel theorem](./heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) says generically the colliding names share original support endpoints, and their distinct index gaps are powers of two. The exact all-depth counting rule must count a *class of equal reads* only once, not count all equal pairs.

The model is independent fair comparison signs in an open strict chamber and generic real values inside that chamber. It is not a law of sign chambers sampled by consecutive primes.

## Renewal at one pair of original endpoints

Write U(g,h) for the probability that the g-gap edge agrees formally up to global sign with the h-gap edge on the same original support, h<g two powers of two. Compute it by the signed transpose integration in the preceding note. Let F(g,h) be the probability the first such agreement, going down from g to smaller gaps, is at h. Then
```
F(g,h) = U(g,h) − Σ_(h<j<g, j dyadic) F(g,j) U(j,h).
```
Indeed after the first agreement the live coefficient vector is ± the normalized j-endpoint pair. Independent signs in the as-yet unread rows then give exactly U(j,h); the sign is irrelevant. This is not an independence assumption for overlapping supports. It uses only independence between earlier and later sign rows in the artificial model.

Using the exact pair table, the first returns from g=8 have probabilities 25/8192 at h=4, 203/1048576 at h=2, and 5351/134217728 at h=1. The much larger *pair* count at h=1 includes paths already counted at h=4 or h=2.

## Exact finite mean and limiting mean per row-site

Start with N entries, and sweep rows 0,…,H, H<N. For each equality class with k named distances and distinct rows, count exactly its k−1 members that have a later match. A g-gap edge starting in row t has max(0,N−t−g) possible positions. No same-row structural collision is possible: the same support and same gap specify the same edge. Thus the generic expected rank defect is exactly
```
Σ_(g>h powers of two, g−h≤H) F(g,h)
    Σ_(t=0)^(H−g+h) max(0,N−t−g).
```
For H=3 this recovers (113N−364)/64 for N≥5. For H=7 and N≥11 it gives (582606823 N−3082085560)/134217728.

There is one limiting constant c=Σ_(g)Σ_(h<g) F(g,h). To hit any smaller dyadic gap, a g-edge must survive the first g/2 inverse steps. The mod-two parity lower counts of nonzero charges across these steps give
```
Σ_(h<g)F(g,h) ≤ ∏_(q=g/2)^(g−1) b(2^popcount(q)),
b(m)=2^(−m) binom(m,floor(m/2)).
```
In particular for g=2^r the bound is 2^(−g(r+1)/8). This is summable even after multiplication by g. Therefore the finite expected defect differs from
```
c [(H+1)N−H(H+1)/2]
```
by O(N+H) with an absolute constant, uniformly for H<N. To bound the error for one (g,h), truncating at H−g+h removes at most g times, each charged at most N; missing boundary positions in retained rows cost at most g(H+1). Sum these errors against F using the convergent first moment. This shows the ratio to total row-sites tends to c when H→∞ with H<N.

The exact g≤8 contribution is 86424167/134217728. The g=16 tail is at most b(2)b(4)^3 b(8)^3 b(16); the rest is less than 2·2^−24 by the exponential bound. Thus
```
0.6439102 < c < 0.6440163.
```
This is an average density of lost read directions per row-site in the stated chamber model, not a density among the quadratically many edges or among actual prime panels.

The [address-versus-bit atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/scattered-reads-can-overlap-borrow-holes.md) also forbids double charging a named overlap; here the necessary correction is a first-hit recurrence, not submask inclusion-exclusion. The [actual prime threshold sweep](https://github.com/eliottcassidy2000/math/blob/cc4e7410a042f5ab24d965e9570c9a18580f385f/research/gilbreath_simultaneous_depth_threshold_sweep_actual_consecutive_core_20261215.md) provides full-rank examples, not this probability law. The [problem card](https://github.com/eliottcassidy2000/each-problem/blob/main/gilbreath/README.md) keeps the prime-2 wall separate.
