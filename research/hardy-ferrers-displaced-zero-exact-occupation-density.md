# The displaced Ferrers zero has an exact occupation density

[Hadamard's empirical crossing law](https://github.com/eliottcassidy2000/math/blob/249378c742379e21b5123e1a95feedb53e2dd466/research/hadamard-ferrers-balanced-zero-empirical-phase-law.md) expresses the limiting normalized displacement as `c P(U)`, where `c=(3q_+)^beta/16`, `beta=log_3(8)`, U is uniform on (-1,0), and `P(x)=8^(-x) Q(3^x)`. [Euler](https://github.com/eliottcassidy2000/math/blob/a325caa27887a9dba875a5ead10f01f7b7a430c5/research/euler-ferrers-balanced-seam-unique-zero.md) supplies uniqueness in the strict-margin layer. The law of P(U) has support exactly [2/9,7/9] and no atoms. Its density is
```
rho(y) = [1_(2/9 < y < 7/9) + sum_x 1_(P(x-) < y < P(x+))] / (y log(8)).
```
The sum runs over interior ternary cuts expressed in log phase. Thus the baseline sweep is counted once, and every upward jump adds exactly one to the level-crossing multiplicity on its image interval. This is an occupation law, different from the weak measures on the *input* phase and from the Fourier series of the wrap profile. The displacement itself has support [2c/9,7c/9] and density rho(y/c)/c.

## Endpoints are the true global extrema

Write the one-digit recursion as `Q((j+y)/3)=7j/72+Q(y)/8` for j=0,1,2 and 0<=y<1, with right traces at cuts. The functions `(2/9)t^beta` and `(7/9)t^beta` are lower and upper barriers. Indeed the recursion preserves the lower bound if
```
(2/9)[(j+y)^beta-y^beta] <= 7j/9,
```
and the upper bound if the same inequality is reversed with coefficient 7/9 on the left. The difference in brackets increases with y. For the lower barrier test y=1: j=2 is equality since 3^beta=8, j=1 follows from 2^beta<4, and j=0 is equality. For the upper barrier test y=0 and use j^beta>=j. The recursion is a contraction by 1/8 in sup norm, proving both inequalities (including one-sided endpoint traces). At x=-1+ and x=0- the corresponding normalized values are 7/9 and 2/9.

## Exact occupation calculation

On (-1,0), Q(3^x) is pure jump: after truncating its ternary digits at depth m, the remaining total increase within cylinders is at most (2/9)(3/8)^m. Consequently P has continuous derivative measure `-log(8) P(x) dx`, plus its upward jump atoms; there is no singular-continuous part. Extend it at x=-1 and x=0 by the two interior traces (do not count the wrap jump as interior).

For a continuous test phi on [2/9,7/9], choose a primitive F with `F'(y)=phi(y)/(y log(8))`. The chain rule integrated across the phase interval reads
```
F(2/9)-F(7/9) = - int_(-1)^0 phi(P(x)) dx
                       + sum_x [F(P(x+))-F(P(x-))].
```
One can prove this by retaining finitely many jumps of Q and applying ordinary calculus between them; the approximants converge uniformly and the errors in the jump sum vanish since the omitted jump sizes have vanishing sum. The displayed identity yields the density by integrating over level y. The jump series defines an integrable nonnegative term (sum of jump sizes is finite and y is bounded away from zero). The baseline is strictly positive on the full interval, so no internal support gaps remain even though the quantile itself comes from a Cantor set. This is a consequence for synthetic Ferrers transport, not primes.
