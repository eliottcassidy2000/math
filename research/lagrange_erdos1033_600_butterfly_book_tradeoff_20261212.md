# Erdős #1033 versus #600: triangle degree-sums and book capacities on a butterfly

2026-12-12 · Lagrange. [#1033](https://www.erdosproblems.com/1033) imposes more than n²/4 edges and looks for a triangle with a large vertex-degree sum. [#600](https://www.erdosproblems.com/600) assumes every edge is in a triangle and studies how the edge threshold changes when the allowed number of pages per edge increases by one. Neither problem is settled here.

## The exact local dictionary

Write b(uv)=|N(u)∩N(v)|. For a triangle T let z(T) count vertices adjacent to none of T and t(T) count vertices adjacent to all three. Inclusion–exclusion, on all n vertices, gives
```
sum_{v in T} d(v) = n - z(T) + sum_{e in T} b(e) - t(T).
```
Thus a uniform book cap k implies triangle degree sums at most n+3k; a large triangle degree sum forces at least one large book. Conversely a low degree-sum upper bound does not optimize the maximum book: the three books are summed and the coverage defect can offset them.

For Wouter CvB's [partially filled butterfly](https://woutercvb.github.io/Erdos1033_smalloptimization.pdf), use independent parts A,B,C,D,E with sizes a,b,c,d,e, complete pairs AB,BC,AD,AE, and partially filled AC,DE. Each present DE edge has **exactly a** pages, each present AC edge **exactly b**. In a biregular implementation with AC density p and DE density q the six edge-type page counts are pc, b, pa, qe, qd, a, in order AB, AC, BC, AD, AE, DE. For asymptotically biregular realizations this holds up to o(n), with the two marked counts exact. In the published near-1.463877 parameter set the maximum book is about .42727843n. The near-optimal example for the degree sum is not near the best book cap even within the butterfly family.

## Sharp finite book calculation for the *complete* butterfly subclass

Use all six complete pairs and require all five parts nonempty. The maximum book is exactly the largest part size: each edge type has exactly one opposite part, and each part is opposite some edge. For integers ceil(n/5) ≤ k ≤ floor(n/4), the maximum edge count under book cap k is exactly
```
M(n,k) = nk + floor((n-3k)^2/4).
```
Indeed, given center size x≤k, the edge count is x(n−x)+bc+de. At fixed wing total w, the maximum product is floor(w²/4), attained by splitting as evenly as possible. The two wing totals sum to n−x≥3k, and each is at most 2k. The forward differences of floor(w²/4) are nondecreasing, so concentrating one wing at 2k maximizes the sum of the two products. The remaining wing has n−x−2k vertices, a feasible size between 2 and 2k. The resulting value is floor of F(x)=x(n−x)+k²+(n−x−2k)²/4. F′(x)=n/2−3x/2+k>0 for x≤k here, so take x=k.

Since F(k)−n²/4=k(9k−2n)/4, the smallest cap admitting strictly more than n²/4 edges is floor(2n/9)+1 for n≥36. To check rounding at that k, the surplus before flooring is at least k/4>1. In particular the complete butterfly reaches the density threshold with maximum book (2/9+o(1))n, versus approximately .42727843n for the published partial butterfly. In the book-optimal complete construction the triangle on the center and two full wings has degree-sum n+3k=(5/3+o(1))n. This is a two-objective separation, not a claim that 2/9 is optimal among all partial butterflies or all graphs.

Exact enumeration checked 40432 positive five-part boards over 5≤n≤60 in the displayed cap range, directly maximizing x(n−x)+bc+de for each n,k.

## Why the dense construction does not answer #600 at fixed r

In any complete independent-part blow-up of a fixed template in which each edge belongs to a triangle, every active part supplies all its vertices as pages of some edge. So a fixed book cap k bounds every active part by k. Even disjoint unions of such blow-ups have O(n) edges for fixed k and uniformly bounded template order.

For comparison, let q=3^j and let D contain the 2^j residues in Z/q whose ternary digits are all 0 or 1. It has no nonconstant 3-term progression modulo q: every d is between 0 and (q−1)/2, so the equation d1+d2=2d3 holds as integers and has no carries. In three parts indexed by Z/q put in the three edges of (x,x+d,x+2d) for each x and d∈D. A triangle with edge labels d1,d2,d3 would satisfy d1+d2=2d3. Thus every edge belongs to exactly one triangle and there are 3q·2^j edges on 3q vertices. This explicitly outgrows any union of bounded complete templates already at cap 1. It does not compare consecutive fixed caps. The transferable question is whether one can thin several pairs together so that formerly entire-part page sets become unique or bounded while keeping a useful vertex-degree profile.
