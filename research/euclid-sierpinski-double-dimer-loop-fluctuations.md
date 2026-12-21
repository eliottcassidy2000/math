# Gaussian fluctuations and exact variance of gasket double-dimer loops

Use the [loop law](https://github.com/eliottcassidy2000/math/blob/b648be0fae6336dbf561fe4fe16f2eb176941b2f/research/euclid-sierpinski-double-dimer-loop-count.md). For level k let L count alternating loops and a=1 for equal root masks, a=0 for different masks. Then
```
E L = (3^k−1)/16+(4a−1)k/8
Var L = [5(3^k−1)−6k²]/64 + (4a−1) k(4k²−15k+17)/96
(L−E L)/sqrt(3^k) -> Normal(0,5/64).
```
At level j let S_j count equal-mask nodes. Let D_j be the centered count of loop births among them, and E_j the centered number of unequal-mask nodes that produce one equal child. Given the past these are independent centered binomial counts with sizes S_j and 3^j−S_j and parameter 1/2. The seam rule gives
```
S_(j+1) = S_j + 3^j/2 − 3D_j + E_j.
```
Births total S_j/2+D_j at level j. Substitute the evolution of S_j into the full sum and center. With r=k−1−j, the resulting martingale sum has multipliers 1−3r/2 and r/2 on D_j and E_j respectively. Its predictable variance is
```
(1/4) sum_j [ S_j(1−3r/2)^2 + (3^j−S_j)(r/2)^2 ].
```
Substitute E S_j=3^j/4+a−1/4 and sum to obtain the exact variance above. Direct finite sums agree through k=11 for both a.

For the limit, Var S_j=O(3^j) by orthogonality of increments in the S_j recursion. Thus the predictable variance divided by 3^k differs from its expectation in L1 by O(3^(-k/2)): sum O((r+1)^2 3^(j/2)) and divide by 3^k. Its expectation tends to 5/64. Expose coins one at a time in breadth-first order to bound every normalized martingale difference by O(k/3^(k/2)). The Lindeberg condition follows, so the [martingale CLT](https://www.stat.yale.edu/~mjk56/MartingaleLimitTheoryAndItsApplication.pdf), chapter 3, gives the stated normal limit. Exposing an entire generation as one increment would not give the same simple small-increment argument.

This does not invoke the AIRR Berry–Esseen working paper for independent real summands: loop counts at different nodes can be dependent because earlier seams determine the later types. No independent-summand normal approximation rate follows from the existence of independent input coins.
