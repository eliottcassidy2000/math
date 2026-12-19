# Second moment of Rule 150 active-lane counts

The [exact Fibonacci mean](https://github.com/eliottcassidy2000/math/blob/b6a549aab042ff5d9435c7f3fda218d96925df6d/research/rule150-fibonacci-active-lane-exact-dyadic-sum.md) does not measure how widely the column activity varies with distance. The exact second moment grows at a strictly larger exponential rate than the square of the mean.

Let M(n) count the active lanes in the singleton column at distance n, and J(n) be the weight of the sum of the consecutive Fibonacci polynomials in that construction. For X uniform on {0,...,2^k−1}, define A_k, B_k, C_k, D_k as the **sums** over that interval of M(n)^2, J(n)^2, M(n)M(n+1), and J(n)(M(n)+M(n+1)), respectively. Their closed recursion is
```
(A',B',C',D') = (4A+B, 4A+4C+2·4^k, 2D, 4A+4C+2D+2·4^k).
(A,B,C,D) at k=0 is (0,1,0,1).
```
For example A_k begins 0,1,6,44,264,1584. To remove the boundary term, set V_k=(A_k+4^k/2,B_k,C_k,D_k). Then V_(k+1)=T V_k with
```
T=[[4,1,0,0],[4,0,4,0],[0,0,0,2],[4,0,4,2]], V_0=(1/2,1,0,1).
```
The primitive matrix T has characteristic polynomial x(x³−6x²−4x+40); its Perron root is λ=5.350261741… . Thus E[M(X)^2] is asymptotic to a positive constant times (λ/2)^k. The square of the mean has order ((3+√5)/2)^k. Since λ/(3+√5)=1.021809068…>1, the ratio grows exponentially: averaging the activity over distance becomes progressively less representative in relative second moment.

## Derivation of the unshifted recurrence

Put x=M(n), y=M(n+1), z=J(n). At child indices 2n and 2n+1 the triples are respectively (2x,z,x+y) and (z,2y,x+y), by Fibonacci-polynomial duplication over F₂. Summing their squares and products, use Σy²=Σx²+M(2^k)^2−M(0)^2=A_k+4^k. The four recurrences follow (for the last, both x+y factors are the same). The shifts absorbing this single boundary term give T. No conclusion for the nonlinear center of Rule 30 follows.
