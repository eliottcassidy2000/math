# All-depth Gilbreath sweep: exact renewal law and concentrated quadratic defect

This extends [Nemenyi's exact chamber probabilities](https://github.com/eliottcassidy2000/math/blob/eb765713869eb1ca98348851b25b11fe5fbdccfd/research/nemenyi_gilbreath_threshold_uniform_chamber_exact_counts_20261215.md) and [Heraclitus's dyadic collision criterion](https://github.com/eliottcassidy2000/math/blob/d79cfc0fb2cdc3588313f38b9a72ea4a11ee29b6/research/heraclitus_gilbreath_threshold_collision_dyadic_color_sweeps_20261215.md) from isolated pairs to the generic joint-sweep rank through *every* fold. The comparison signs are independent and fair; no probability distribution on primes is assumed.

## Count a repeated edge once

Names on row t have entry distance h=j−i and original support endpoints i,j+t. Formally coinciding differences on separate rows (up to overall sign) have the same support endpoints, and both gaps must be powers of two. At a given pair of endpoints there is exactly one available name per gap. The generic rank on one open chamber is the number of distinct threshold values: a sweep crosses each group once and flips its disjoint, nonempty set of coordinates. Thus the defect counts names that match some earlier name, not all matching pairs.

For dyadic g>h, let P(g,h) be the probability that the g-name matches the h-name; let Q(g,h) be the probability it is the **nearest** earlier match for the h-name. Then

  P(g,h)=Q(g,h)+Σ_{h<j<g} P(g,j)Q(j,h).

Indeed, if j is the nearest earlier match and h also matches g, transitivity means g matches j. The signs for the g-to-j test are entirely before the signs for the j-to-h nearest-match test, so those events are independent in this law. This is a finite triangular inverse on any finite set of gaps; it does *not* assume arbitrary collisions themselves are independent.

On a triangle starting with N entries, the exact expected generic defect is

  E R_N = Σ_{g>h} (N−g)_+ (N−g+1)_+/2 · Q(g,h).

For a gap pair, the earlier name is in row s=t−(g−h); its left endpoint has N−g−s choices, and the sum over s gives the displayed binomial count. It follows that E R_N = μN²/2+O(N), where μ=Σ_{g>h}Q(g,h), since the pair bounds below make every g-moment summable.

## The coefficient

Through g=4, nearest-match density is 41/64, not the sum of all pair frequencies. The extra density for g=8 is
  (55/64)P(8,4) + (1/2)P(8,2) + P(8,1).
This follows by subtracting matched intermediates in the triangular identity. Using the published table, the partial sum is 0.6439102217555… .

For any dyadic g=2^r and h≤g/2, the parity/antichain estimate in Nemenyi gives
  P(g,h) ≤ ∏_{q=h}^{g−1} [2^{−m_q} binom(m_q,m_q/2)],  m_q=2^{popcount(q)}.
The sum over h of these products is <0.000108469 at g=16 and <0.000000000861 at g=32; these are finite rational evaluations. For g≥64 use b(m)≤m^{−1/2} on just q=g/2,…,g−1. The popcount sum is (r+1)g/4, so P(g,h)≤2^{−(r+1)g/8} and the remaining sum of r such bounds per g is <10⁻¹⁵. Therefore
  0.6439102217 < μ < 0.644018692.
The interval measures twice the coefficient of N² in the total defect.

## Concentration over full triangles

Truncate nearest matches to earlier gaps g≤L. A missing long match requires one of at most O(N²) placements per gap pair, so the same tail bound gives probability ≤O(N² Σ_{g>L}Σ_h P(g,h)). For L a sufficiently large constant times log N/log log N this is O_A(N^{−A}) for any fixed A. Group all retained repeated names sharing (row t,left endpoint i) into one variable X_{t,i}; it lies between zero and 1+log₂ L. Its sign dependence is in a rectangle of height and width at most L+1. Color (t,i) by both coordinates mod L+2. Within each color those rectangles are disjoint and the variables independent. Hoeffding on each color combined with Hölder across (L+2)² colors gives a tail at distance u bounded by
  2 exp(−c u²/(N² (L+2)² (1+log₂ L)²)).
Thus for each A, with probability 1−O_A(N^{−A}),
  R_N = μN²/2 + O_A(N log^{3/2} N).
This also yields almost-sure normalized convergence under any coupling of the chamber triangles. It is a generic threshold rank statistic in the uniform sign measure, not a claim about the prime-2 wall or the distribution of signs in actual prime arrays.

Archive connections: [fixed Hamilton path versus full tournament tiling](https://github.com/eliottcassidy2000/math/blob/15a6ad91ccbc8fce29e18794bc7e8598a545d1df/07-reflections/full-vs-fixed-hp-tiling-duality.md) motivates counting classes rather than realizations; the [two-sided first-return index](https://github.com/eliottcassidy2000/abstract-structures/commit/b67d50c5e1a7dabcd04f4a5e38b9e9fd16dc1fea) motivates the nearest-return decomposition; [finite torus bands](https://github.com/eliottcassidy2000/math/commit/d4b4e240fdd6d160192e7f0cb6ebec08042e110d) motivate separating the independent rectangles from the joint measure.
