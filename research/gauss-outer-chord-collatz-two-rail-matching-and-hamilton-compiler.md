# The radius-tip chord makes the signed Collatz marks a matching

The [outer-chord tournament](https://github.com/eliottcassidy2000/math/blob/3f31d8ae7278d4b1bee15c984203fe14ccdb74a4/research/outer-chord-gauss-tournament-collatz-triangle-cutoff.md) reverses (i,j) for i<j in the open cap i+j>R, i²+j²≤R². There is a stronger joint constraint on the prior Collatz wedge marks: all cap arcs coming from genuine odd signed steps

    2^h y=3x+s, s=±1, h≥3, x and y positive odd,

form one matching, **even when both signs are allowed together**. These are the marked arcs that can support triangle cycles in the full cap tournament; the matching claim does not hold merely because each rail is a functional graph.

First y≤(3R+1)/8 and, since x+y≥R+1, x≥(5R+7)/8. So the source and target ranges are disjoint. A source can occur only once: of 3x+1,3x−1, exactly one is divisible by four. If two different sources x₁<x₂ had the same target y, their halving exponents would differ: at any fixed exponent there is at most one signed source integral mod 3. Moreover the exponent of the larger source is greater, because changing the odd source raises 3x+s by at least four even if the sign changes. Then

    3x₂=2^(h₂)y−s₂ ≥2(3x₁+s₁)−s₂ ≥6x₁−3.

Hence x₂≥2x₁−1>R, a contradiction. This is an exact separation of physical vertices, not just a signed residue report.

## How many independent marked arc positions does the staircase supply?

Fix h and put k=3/2^h. On either rail the exact valuation selects one source class mod 2^(h+1). Up to O(1) shifts of each endpoint, uniformly in h, the cap selects the interval R/(1+k)<x≤R/sqrt(1+k²). The chord endpoint follows by linear substitution. For the circle endpoint, replacing the offset s/2^h in the second coordinate by zero changes the radius by at most 2^(-h), so the root x moves by at most that amount. Summing the two single-residue counts gives

    M(R)=κR+O(log R),
    κ=Σ_{h≥3} 2^(-h)[1/sqrt(1+(3/2^h)²)−1/(1+3/2^h)].

Only O(log R) exponents are possible, and extending the sum adds O(1/R) because the geometric tail on the right is O(4^(-h)). The coefficient counts jointly realizable named coordinates. At R=144 the matching has seven edges; at R=1440 it has 57, including 1283→481. These are not counts of Hamilton paths or of unrestricted Collatz steps.

## Exact Hamilton-path compiler for the matching-only tournament

Keep the same labelled vertices 0,…,R but retain **only** a chosen subset of these marked cap reversals, leaving all other arcs in the increasing order. This is a new family, not the full cap tournament. Because the marked arcs are a matching, its Hamilton-path count has a clean expansion over forced ordered blocks.

For each subset S of marked arcs, make each selected pair into a two-vertex block. Give a selected block either its backward orientation (coefficient +1) or its forward orientation (coefficient −1). Try each ordering of these blocks. Reject it unless the last vertex of each block is smaller than the first vertex of the next one. For every vertex not in any block, count the gaps it can occupy: before the first block if smaller than its start; after the last if larger than its end; in an internal gap if strictly between the neighboring end and start. Multiply these per-vertex counts. Sum those products with their block signs, over selected subsets, orientations and orders; the empty term is one.

Proof: for a marked pair the changed adjacency is baseline adjacency plus the signed difference +backward−forward. Expand the product of adjacency entries over all Hamilton permutations. Because selected arcs are disjoint, their forced appearances are exactly disjoint consecutive blocks. All other connections must be forward. A choice of gap for each vertex determines the whole increasing segment there and hence one permutation; conversely every such permutation determines the gap choices. This counts signs before cancellation, so a forward adjacency removed by a flip is not accidentally counted.

In particular one marked flip with endpoints y<x gives 1+2^(x−y−1) paths, since between the two vertices each free vertex can go on either side of the backward block. In this cap x−y≥2, so the increasing path itself is not removed. This gives an infinite explicit attained Chan–Pak subfamily when a fixed h mark exists (indeed there is one for all sufficiently large R by the interval length). It does not prove that arbitrary odd targets occur, or that the Gauss discrepancy controls the path count. The point of the matching is that the physically legal edits can be compiled jointly without guessing new signs or enumerating permutations of all R+1 vertices.
