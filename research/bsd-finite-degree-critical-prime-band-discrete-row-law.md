# Near the finite-height prime cutoff, the optimal number of precision rows is discrete

The [fixed-degree prime-bank result](https://github.com/eliottcassidy2000/math/blob/30d7f43ffa16657977fdd260c545753e892a33fe/research/bsd-finite-auxiliary-degree-prime-cutoff.md) places the useful primes at q=O(alpha h), where alpha=rho/n. The continuum area cannot resolve that outer band: the q-adic side has only finitely many rows. Here is its exact limiting profile and the matching cutoff constant 19.6. We retain the separate Chapter 15 test and its uniform staircase certificate. This is not the fused transfer or a global rank assertion.

Let c=49/50, D=q+1, and take alpha→0, h→∞, alpha h→∞ with t=D/(alpha h) converging to a fixed positive number. For a prime with this scaled position, maximize credit minus exact coefficient-height charge over integer block length and admissible staircase, or omit the prime. Normalize the net contribution by alpha log(q)/D. Its limiting optimum is
```
F(t) = (c t/2) max over integers m≥1 of
            m * [1 − sqrt(t(m+1)/(40c))]_+² .
```
In particular, for every fixed t<20c there is a profitable certificate along all sufficiently advanced rungs; none can pay past t>20c. For t just below 20c the optimum uses one precision row. Its exact switch to two rows occurs at
```
t₁ = 20c * ((sqrt(2)−1)/(sqrt(3)−1))².
```
At the switch either choice works. Between switches the same optimal row count is retained while the block length moves continuously before integer rounding.

## Derivation

By [Newton separation with actual powers](https://github.com/eliottcassidy2000/math/blob/e16720dfdcba537920e42120232e6c4ad58dfc0e/research/bsd-actual-power-staircase-carry-loss.md), a straight cut through the two budgets x=2rho h/L and y=nh/(10L)=x/(20alpha) dominates any admissible staircase. Use q-axis intercept U>x, Phi-axis intercept V=y/(1−x/U). Moving the line down to (x,y) only adds allowed cells, and its intercept does not exceed that of the dominated staircase. Each of the excluded cells contributes D coefficient directions under the degree cap. For q-row a<U the excluded Phi-page count is ceil(V(1−a/U)). Thus define
```
S(U)=sum_(integer 0≤a<U) (1−a/U),      r=x/U.
```
The exact count lies between V S(U) and V S(U)+ceil(U); this time we do not approximate the sum over a by an integral.

Credit normalized by alpha log(q)/D is c t x/2. Ignoring Phi rounding, the corresponding height charge is (h/(h+1)) t²x S(U)/(40(1−r)). First set h/(h+1)=1, which changes the same optimization only by replacing t in its square-root factor by t h/(h+1). For fixed U, the relaxed maximizer either omits the prime or takes r=1−sqrt(t S(U)/(20c)). The optimized contribution is c t U/2 times the square of that positive part. Its degree occupancy is
```
D V/h = t U r/(20(1−r)) = c (U/S(U)) r(1−r) ≤ c/2,
```
since the left Riemann sum S(U) is at least U/2. In particular this relaxed maximizer never needs to spend more than 49% of the degree, even at a row transition. The degree constraint that was ignored for the upper bound is therefore slack for every positive optimizer.

On an interval between successive integers, put j=ceil U and b=j(j−1)/2. Then S(U)=j−b/U. Up to an overall constant the square root of the positive net is the positive part of sqrt(U)−sqrt(k(jU−b)), with k=t/(20c). Within its positive region, the sign of its derivative is the sign of j(1−kj)U−b. If kj≥1 the sign is nonpositive; otherwise it goes from negative to positive at most once. There is no strict interior maximum. For 0<U≤1, S(U)=1 and the maximum is at U=1. Hence take U=m integral, with S(m)=(m+1)/2, giving the formula. For a fixed t>0, only finitely many m can give positive value. For the lower bound choose the maximizing m and r, and round L=2rho h/(m r) to one of its nearest integers. It tends to infinity, and the Phi-rounding error in normalized cost is O(alpha ceil(U)), which vanishes. For the upper bound the finite-h prefactor cannot change the limiting finite menu of positive integer candidates. These arguments also justify the endpoint by continuity and omission.

At integer m the unscaled expression is m(1−sqrt(k'(m+1)))² on its positive branch, with k'=t/(40c). As a function of real m it is unimodal: the derivative sign in this branch is that of 1−2delta+k'/delta, where delta=sqrt(k'(m+1)). This is strictly decreasing in delta. Hence if row counts 1 and 2 tie no later count can beat them, and equating their square roots gives t₁ as written. The same comparison prices each adjacent-row switch.

## Connections

* [Euler's movable degree cap](https://github.com/eliottcassidy2000/math/blob/d9a7a6fc23f81ccc91a56de3bbf3ea68daf2aefa/research/euler-bsd-fused-mixed-regime-degree-cap-frontier.md) describes a continuous slope bend when a jet budget is high. The bend here instead comes from crossing an integer precision row; its optimum stays strictly under the cap.
* [Ferrers divisor staircase](https://github.com/eliottcassidy2000/math/commit/e78173e3e7bcbc625bf643de4c8f9dbb74a32a78): retaining a discrete short side and only integrating the long side is essential; integrating both loses the last profitable primes.
* [Weighted prime-precision cut](https://github.com/eliottcassidy2000/math/blob/355dbe59a4b000f7eb5cb7a265c5efe1c2aa8298/research/bsd-paired-lift-padic-precision-cut-frontier.md): the row spent on exact precision must remain named, rather than subsumed into one real height.
