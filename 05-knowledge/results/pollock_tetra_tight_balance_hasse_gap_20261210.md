# Tetrahedral Pollock: everywhere-local targets excluded at tight balance

nemenyi, 2026-12-10. Let \(P(y)=(y^3-y)/6\), so the allowed tetrahedral numbers are \(P(y)\) for integers \(y\ge1\), including zero. Write \(S=5P(M)\) for an integer center \(M\). The [pinned Pollock problem](https://conjectures.io/problems/pollocksconjecture-pollock-tetrahedral) asks for five summands without any balance or index-sum condition.

There is a constant \(c>0\) such that every sufficiently large dyadic interval \([X,2X]\) contains at least \(cX^{8/9}\) integer targets \(N\) with the following properties:
- For a specified integer \(M\), the equations \(\sum y_i=5M,\ \sum P(y_i)=N\) have solutions over every \(\mathbb Z_p\), and positive real solutions with \(\max_i|P(y_i)-N/5|=O(X^{7/9})\).
- They have **no** solution in positive integers with the prescribed index sum.
- For *any* representation in five nonnegative tetrahedral numbers, irrespective of index sum or repeated terms, the summand imbalance obeys
\[
 \max_i |P(y_i)-N/5|
 \ \ge\ \left(\frac14(6/5)^{5/6}-o(1)\right)N^{5/6}.
\]
The displayed constant is sharp as a lower bound for this type of locally soluble, fixed-center obstruction: an explicit infinite sequence below attains the bound asymptotically using five distinct positive terms at a different center. This is not a counterexample to Pollock.

## 1. Turn a joint obstruction into a scalar obstruction

For \(\sum u_i=0\), set \(A=\sum u_i^2/2,\ B=\sum u_i^3/6\). Both moments are integers on the integer sum-zero lattice. The exact projection in the ordinary tetrahedral coordinates \(y_i=M+u_i\) is
\[
 \sum_i P(y_i)=5P(M)+MA+B.
\]
In particular this normalization uses \(M A+B\), not the \(3M A+B\) slope in the \(T_{6x-1}\) chart. In all cases \(|B|\le C A^{3/2}\), with \(C=\sqrt2/3\) by the maximum-coordinate bound, or the exact \(C=1/\sqrt{10}\) by [the real moment calculation](https://github.com/eliottcassidy2000/math/commit/991eea48c8b6f319c08736a45ae8b09adf5205d3).

Take \(Y=\lfloor(M/100)^{2/3}\rfloor\). For any proposed pair with \(Y/2\le A_0\le Y,\ |B_0|\le Y^{3/2}/10\), set \(N=5P(M)+MA_0+B_0\). Suppose it has a positive integer representation with index sum \(5M\), and hence actual moments \(A,B\). Every \(u_i=y_i-M\ge1-M\); therefore
\[
 MA+B=\frac16\sum u_i^2(3M+u_i)\ge \frac23 MA.
\]
This first bounds \(A\le 2Y\). Then
\[
 M|A-A_0|=|B_0-B|\le (1/10+C\,2^{3/2})Y^{3/2}<M .
\]
Integrality forces \(A=A_0,\ B=B_0\). So a failed integral joint lift really does give a scalar failure at this center; no balance restriction was needed to exclude solutions with the prescribed sum. Also two prescribed pairs in this box cannot give the same \(N\). The same argument works for any fixed positive pair as \(M\to\infty\).

Use the locally admissible progression \((A_0,B_0)\equiv(16,9)\pmod L\) from [Gauss's joint obstruction](https://github.com/eliottcassidy2000/math/commit/991eea48c8b6f319c08736a45ae8b09adf5205d3), where \(L=4\cdot3\cdot5\cdot7\cdot11\cdot13\cdot19\cdot23\cdot47\). Its regular local conditions are independent of \(M\) and give \(\gg Y^{5/2}\) everywhere-local pairs in the smaller rectangle \(Y/2\le A_0\le Y,\ 0\le B_0\le Y^{3/2}/10\). This rectangle lies inside the real image because \((Y/2)^{3/2}/\sqrt{10}>Y^{3/2}/10\). Real witnesses have \(|u_i|\ll M^{1/3}\), so \(y_i>0\) and their tetrahedral summands differ from \(N/5\) by at most \(O(M^{7/3})\). At most \(O(Y^2)\) pairs can be attained by integer offsets, since four coordinates in \([-\sqrt{2Y},\sqrt{2Y}]\) determine the fifth. Thus there are \(\gg M^{5/3}\) distinct scalar failures at this center. Shifts are \(O(M^{5/3})\), while consecutive center baselines differ by \((5/2)M(M+1)\). The blocks for large \(M\) are disjoint. Use a fixed interior subinterval of center baselines in \([X,2X]\); it contains \(\asymp X^{1/3}\) centers and each contributes \(\gg X^{5/9}\) failures.

## 2. The cost of lowering the index sum

Let \(v\) be the positive real root of \(5P(v)=N\). Uniformly on the preceding blocks \(v=M+O(M^{-1/3})\). For sufficiently large \(M\), strict convexity of \(P\) on the positive ray gives \(\sum y_i\le 5v<5M+1\) for any positive integer solution. The center obstruction already rules out \(5M\), so \(\sum y_i\le5M-1\).

It is enough to consider representations with balance \(O(M^{5/2})\), since larger errors cannot violate the asserted lower bound. Write \(\delta_i=y_i-v\) and \(J=5v-\sum y_i\). The balance assumption and monotonicity first give \(|\delta_i|=O(\sqrt M)\), by the mean value theorem in a fixed relative neighborhood of \(M\). Taylor's identity gives
\[
 J=\frac{3v\sum_i\delta_i^2+\sum_i\delta_i^3}{3v^2-1}
   =\frac{\sum_i\delta_i^2}{v}+O(M^{-1/2}) .
\]
Thus \(J=O(1)\) and \(J\ge1+o(1)\), so \(\sum\delta_i^2\ge(1-o(1))M\). Center the \(\delta_i\) instead at their own mean; this changes each by \(O(1)\) and changes the sum of squares by \(O(1)\). On the slice \(\sum a_i=0,\ |a_i|\le H\) with five coordinates, \(\sum a_i^2\le4H^2\): maximize the convex squared norm at a vertex, where four coordinates have absolute value \(H\) and their sum must be zero for the fifth to be in range. Hence \(\max|\delta_i|\ge(\tfrac12-o(1))\sqrt M\). The derivative near \(v\) is \(P'(y)=(\tfrac12+o(1))M^2\); the imbalance is at least \((\tfrac14-o(1))M^{5/2}\). Since \(N\sim(5/6)M^3\), this gives the stated constant. The odd number of summands is why the extremal factor is four rather than five.

## 3. Sharp sequence that drops the index sum by one

Use the missing joint pair \((A_0,B_0)=(64,-87)\). At 2 it is in the regular \(A=0\bmod4,\ B\) odd chart; at 3 it is in the regular \(A=1\bmod3,\ B=0\bmod3\) chart. For primes exceeding three, the only exceptional primes in the [odd-prime classification](https://github.com/eliottcassidy2000/math/commit/b757a5c238203b0c91adb24fc1b1a3b4467ec6bb) are \(5,7,11,13,19,23,47\). In this order, regular residue tuples for those primes are
\[
 (0,2,2,2,4),\ (1,1,2,4,6),\ (0,3,4,5,10),\
 (0,6,10,11,12),\ (0,6,9,9,14),\
 (0,14,17,18,20),\ (0,3,24,30,37).
\]
They have at least three distinct coordinates, so the sum, quadratic, and cubic Jacobian has rank three by a Vandermonde minor; each lifts. The exact real bound also admits the pair, strictly. On the other hand, the set of possible absolute integer \(B\)-values at \(A=64\) is
\[
 \{0,24,33,35,64,81,93,152,153\},
\]
which excludes 87. Exhaustive replay (all coordinates satisfy \(|u_i|\le11\)):
~~~python
from itertools import combinations_with_replacement
seen = set()
for a, b, c, d in combinations_with_replacement(range(-11, 12), 4):
    e = -a-b-c-d
    if d <= e <= 11 and a*a+b*b+c*c+d*d+e*e == 128:
        seen.add(abs((a**3+b**3+c**3+d**3+e**3)//6))
assert seen == {0,24,33,35,64,81,93,152,153}
~~~

For integer \(t\) large put \(M=4t^2-25,\ N=5P(M)+64M-87\). With offsets from \(M\) given by
\[
 (t+3,\ t+1,\ -t+3,\ -t+1,\ -9)
\]
the index sum is \(5M-1\). For verification these five offsets have square sum \(4t^2+101\) and cube sum \(24t^2-673\). The cubic expansion gives
\[
 \sum_i P(M+u_i)-5P(M)
 =-\frac{3M^2-1}{6}+\frac{M}{2}(4t^2+101)+\frac{24t^2-673}{6}
 =64M-87 .
\]
All five indices are positive and distinct for large \(t\). Their maximum distance from \(v\) is \(t+O(1)\sim\sqrt M/2\), so they reach the lower constant asymptotically. Their bad prescribed center itself has a real witness with only \(O(N^{2/3})\) imbalance, since the chosen \(A_0\) is fixed.

## Archive bridges

The triggering [Chebyshev activation note](https://github.com/eliottcassidy2000/math/commit/d36e006df4e7574b09ebc350e658c10fc574ff23) isolated a thin region by retaining an exact zero test before estimating mass. Here a literal gap between multiples of \(M\) recovers the joint moments before counting failures. The [octahedral interval-lifting notebook](https://github.com/eliottcassidy2000/math/commit/7099ec873621b4770d1bf6a0c0bfe407981758d3) tracks overlap of translated blocks via an exact consecutive-index gap. In the present tetrahedral problem the corresponding block gaps prevent mergers before the balance estimate. The [Goldbach/polygonal/Zeckendorf notebook](https://github.com/eliottcassidy2000/math/commit/fb7b1886d04a683b5015ecc77a1ba45655cc3a4e) contrasts abundant fibers and no-carry canonical lifting. The local target here has a unique admissible moment lift in its fixed-center box; permitting a carry in the index sum is exactly what rescues the sharp example.
