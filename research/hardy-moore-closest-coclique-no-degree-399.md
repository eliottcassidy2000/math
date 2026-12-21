# Comparison degree 399 cannot occur

Conditional on a degree-57 Moore graph and its maximum 400-point cocliques. The comparison graph joins two at overlap 343. [Hadamard's characterization](https://github.com/eliottcassidy2000/math/blob/f32b9c7b0128ad686396bc13884578a14e0c8e0a/research/hadamard-moore-coclique-perfect-code-plane.md) identifies comparison neighbors with projective planes in the 2-(400,8,1) point design of a coclique. [Cauchy's line law](https://github.com/eliottcassidy2000/math/blob/bc8cb094674ffbaeb7fbe3a7b32164da98f36efa/research/cauchy-moore-coclique-plane-intersections-295.md) gives pairwise intersection eight of their point sets. The degree bound is 400, and [degree 400 gives a whole star component](https://github.com/eliottcassidy2000/math/blob/b06bb75fd43ec81757fc05b8e702c98cbd7a1/research/hardy-moore-projective-coclique-component-star.md). Here the next degree, 399, is impossible.

Suppose a coclique has m=399 comparison neighbors. Write B for the 399×400 incidence matrix of their plane point sets, r=Bᵀ1 for its column sums, and a=57·1−r. A point lies on at most 57 switching planes: each would contain 56 other points, but the stronger count is to look at design lines *not through the point*. Each plane through it uses 49 such lines; a point and a nonincident line determine at most one subplane. There are 2,793 ambient lines not through the point. Thus every a_i is a nonnegative integer. The all-one vector computations using BBᵀ=49I+8J give
```
Σa_i = 57(400−m),
Σa_i² = 49(400−m)+8(400−m)².
```
At m=399 both sides are 57. Consequently a is the indicator of a 57-set Z. For each existing plane its intersection with Z is 8, since Ba=(57²−49−8m)·1. Append a as the 400th row to form `B'`. This square matrix has row and column sums 57, and `B'B'ᵀ=49I+8J`. Invertibility and commutation with J give `B'ᵀB'=49I+8J`.

A pair of points in Z therefore belongs to exactly seven of the existing switching planes. All pairs on their ambient design line are contained in the *same* collection of existing planes, because a switching plane is closed under joining two points. Thus every pair on that design line has the same existing count seven and is completed by the appended row. The whole line is in Z. Hence Z with its internal design lines is a 2-(57,8,1) design, i.e. a projective plane of order seven (each point is on eight lines and any two lines meet). Hadamard's converse makes Z a real additional comparison neighbor, contradicting 399.

Thus any component other than a degree-400 star has maximum degree at most 398. This uses only one missing block; it does not imply a general completion theorem for 398 or fewer switching planes.
