# Code 10 has a literal pentagon of continuous optimizers

December 10, 2026. [The exact code-10 clock](tournament_six_mask_code10_all_odd_orders_pentagonal_certificate_20261210.md) identifies five pairs of rays and the flat corrections that keep the odd integer rounding loss. The flat locus has a simple global shape: **the five strictly concave charts are the vertices of a single polygonal cycle of maximizers, with no filled interior and no other pieces**.

At population mass \(n>0\), there are **exactly \(5n/6\)** integer zero-loss ray populations if \(6\mid n\), and none otherwise. On the **even centered near-regular rail**, every one of those populations attains the continuous signed ceiling as an actual tournament. The count is of population vectors, not of tournament isomorphism classes.

## The five segments and no others

Use the notation of the linked code-10 note. Its global bounds force every continuous maximizer into the ten rays \(U\) and preclude using all five pairs. The latter holds for real populations too: if all five pairs are occupied, subtract a common sufficiently small positive amount from one ray in each pair and apply the homogeneous bound on \(Q(y+zv)\). Rotate the pair cycle to make \((1,3)\) absent. The remaining eight rays are exactly the tight set inside \(U\) of chart \(A=(0,2,6,31)\), \(p=(1,1,2,2)/6\).

The outside quadratic on that chart is copositive. At a zero on its positive support it must be positive semidefinite and singular there. As certified in the code-10 note, only the two pairs \((7,15)\) and \((14,30)\) can do this, with null counts \((2,1)\) and \((1,2)\), respectively. The active tangent square is strictly positive definite, so it fixes the active coordinates for each outside amplitude \(t\). At mass \(n\) the first branch is
\[
 \begin{array}{c|rrrrrr}
  i&0&2&6&31&7&15\\ \hline
  x_i&n/6+t&n/6-t&n/3-2t&n/3-t&2t&t ,
 \end{array}
 \qquad 0\le t\le n/6.
\]
For the second branch the active increment from \(np\) is \(t(-1,1,-1,-2)\) in the listed chart order, and the outside counts are \(t,2t\) on \(14,30\), with the same interval. These shifts follow from the tangent matrix in the linked note by multiplying \(H^{-1}g\), or by the two specified stationary endpoints and uniqueness of the active square center. At positive \(t<n/6\) each branch has support on exactly three adjacent ray pairs. At the upper endpoint it becomes the next vertex chart.

In cyclic order the vertex chart supports are
\[
 (0,2,6,31),\ (0,7,15,31),\ (1,3,7,15),\
 (1,3,14,30),\ (2,6,14,30).
\]
Pair rotation carries the computed branches around the five edges. Their open interiors have five distinct supports (each uses three successive pairs), and their endpoints connect precisely the listed neighboring charts. This proves the polygonal cycle claim including exclusion of any higher-dimensional maximizer.

## Integer zero loss and the even lift

On the first segment, \(x_{15}=t\) is integral, and \(x_0-t=n/6\) is integral. By symmetry every zero-loss integer point requires \(6\mid n\). At \(n=6q\) each segment has precisely \(q+1\) lattice points; every vertex is counted twice, so the total is \(5(q+1)-5=5q\).

On each open-segment support the preferred ray comparisons can be switched to a transitive order. Here is the small check: orient each ray with its preferred sign from the first listed ray on the corresponding support. Its six switched outdegrees, in order along the rows below, are \(5,4,3,2,1,0\):
~~~text
(0,2,6,7,15,31)
(0,1,3,7,15,31)
(1,3,7,15,14,30)
(1,3,2,6,14,30)
(2,6,14,30,31,0)
~~~
These checks use only the signed code-10 determinants; endpoints inherit a suborder.

For an even total population along a transitive seam order, give the odd-sized rays alternating excesses \(+1,-1,+1,-1,\ldots\) of plus over minus vertices, and the even-sized rays excess zero. There are an even number of odd rays. Orient interray comparisons with the maximizing transitive sign multiplied by the two antipodal signs. An odd ray has external skew \(+1\) or \(-1\) at each vertex and can use a regular internal tournament. An even ray has external skew either zero throughout, or \(+2,-2\) on its two equal antipodal halves. In the first case use any near-regular internal tournament; in the second take one whose internal skews are the opposite \(-1,+1\) on those halves. This gives final row skew \(\pm1\) at every vertex and all maximizing seam signs, as required for the centered near-regular score. Centering is important here; unlike the odd regular case it is not invisible to the uncorrected raw \(0/1\) bilinear reading.

Thus the positive-deficit odd clock is the arithmetic trace of a genuine pentagon: the continuous zero set is one-dimensional, its even integral zero sets grow linearly, and the step across a full edge needs total order divisible by six.
