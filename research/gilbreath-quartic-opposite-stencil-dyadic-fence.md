# A dyadic fence for integer quartic apex collisions

The [anchoring and ternary fence](https://github.com/eliottcassidy2000/math/blob/c7d0437c031ebcfb588a9402c32e64ff6a6797e3/research/gilbreath-four-site-quartic-real-collision-cross-stencil-exclusion.md) reduces a potential rational collision to two alternating stencils with opposite raw signs. Write their positive sites (a,b,c) and (u,v,w), and thus require 3(a^j+u^j−b^j−v^j)+c^j+w^j=0 for j=1,…,4. Clearing denominators gives an integer solution. Besides the condition 3|c,w, there is an exact dyadic parity fence:
- both terminal offsets c,w are even, and
- a+u and b+v have **the same number of odd summands**: zero, one, or two.

In fact modulo 16, fourth powers are the parity indicators. Let L and R be the numbers of odd summands in (a,u) and (b,v), and T the number in (c,w). Then 3(L−R)+T≡0 mod 16, whose left side is between −6 and 8. Its only possible zero with T∈{0,1,2} is T=0 and L=R. So this conclusion needs only the fourth equation. The endpoint fence becomes 6|c,w. If all three offsets in each shape are already even (as with prime-based offsets), dividing out the common power of two before applying the fence matters. In particular the two terminal offsets cannot carry the globally least dyadic valuation in a nontrivial solution.

A further exact check is available without higher powers: the second and first equations imply c+w is even and
```
(a−b)+(u−v) = −(c+w)/3.
```
Thus the sum of the middle gaps is a positive even integer, independently of monotonicity. The parity fence is a necessary filter, not an exclusion of all integral quartic collisions or a bound on the Gilbreath wall.
