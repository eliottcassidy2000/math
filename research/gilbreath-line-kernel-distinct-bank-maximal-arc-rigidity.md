# Distinct optimal line-kernel banks are rigid in four or more phases

Use the [exact repeated-view line-kernel budget](https://github.com/eliottcassidy2000/abstract-structures/blob/bb5dc60523cdaa7e5ec069d9ac44a67e0339c844/abstract-concepts/gilbreath-line-kernel-exact-all-loss-budget.md). In k coefficient phases over F_q, a view is one point of PG(k−1,q); every projective line needs at least t reports. For k≥4 a bank of **distinct** views meets the repeated-view optimum only when t=1, q, or q+1 (for 1≤t≤q+1). At t=1 the only extremizer is a hyperplane. At t=q it is the complement of a point. At t=q+1 it is the entire projective space. For 1<t<q, repeats are necessary to attain that lower cost, regardless of which distinct views are physical.

## The complement is a maximal arc

For t≤q the optimum from the earlier theorem is t[k−1]_q, where [a]_q counts the points of PG(a−1,q). There is an omitted point. The line-star count at *any* omitted point must be tight. Therefore every line that meets the complement Z contains exactly b=q+1−t points of Z, and all other lines contain zero. In particular any projective plane through a point of Z has exactly M=1+(b−1)(q+1) points of Z by counting rays from that point. This is the standard maximal-arc condition, derived here without a classification theorem.

If b=1 then Z is a singleton, because any two points determine a line. If b=q then the report bank contains every line joining two of its own points: a line with two reported points cannot have b=q omitted points, so it has none. The report bank is therefore a flat, and its known size [k−1]_q makes it a hyperplane. t=q+1 forces every point.

## Dimension three forces trivial degree

Assume 1<b<q. In any plane through a point of Z there is a line disjoint from Z: counting incidence gives M(q+1)/b secants and q(q+1−b)/b disjoint lines. Take a projective 3-space containing that plane. It contains exactly J=1+(b−1)(q²+q+1) points of Z by the line-star count. The q+1 planes through the disjoint line partition those points; each such plane contains either zero or M. Consequently M divides J. But J=qM−(q−b), and 0<q−b<M, contradiction. This applies in every dimension at least three.

## Why the extra phase matters

With only three coefficient phases the exact distinct-bank question is equivalent to a degree-b maximal arc in the plane. Incidence with disjoint lines forces b to divide q when 1<b≤q (the disjoint-line count above must be integral). At any even q≥4, b=2 is attainable: in homogeneous coordinates take the q affine conic points (1,t,t²), the point (0,0,1) and its nucleus (0,1,0). A line through the nucleus meets exactly one of the conic points plus the nucleus; a line not through the nucleus meets either zero or two of the conic points, as follows by solving the separable binary quadratic (including the point at infinity). Its complement has q²−1 distinct views and meets the optimum for t=q−1. This explicitly separates three coefficient phases from four. The result is universal in the mathematical line-kernel model; it does not characterize which lines are attained by the actual prime selectors or constrain their integer heights.
