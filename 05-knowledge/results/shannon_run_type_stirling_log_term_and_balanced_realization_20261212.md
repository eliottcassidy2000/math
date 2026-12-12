# Sharp Stirling loss: the log term and simultaneous realization on any quotient

This sharpens [Gauss's unbounded run-type correction](https://github.com/eliottcassidy2000/math/commit/6bfc2eec030429b81f5575ef438b17dfc91eca8f). Let δ(j)=log(j!)−j log j+j for j≥1 and δ(0)=0, d_l=δ(l)−δ(l−1), and K=Σ_l d_l². All logs are natural.

**One class.** With Σ_m m M_m=k, the exact maximum correction satisfies

    max Σ_m δ(M_m) = √(2Kk) − (1/8) log k + O(1).

**Any fixed strongly connected quotient.** For class sizes k_i proportional to N with positive proportions bounded away from zero, the maximum correction among actually realizable run types is

    √(2K) Σ_i √k_i + O(log N).

This holds even with both endpoint classes prescribed and with every quotient edge required to occur. Thus the connected-traffic constraints need not reduce the leading square-root constant. The one-class logarithmic coefficient is not asserted for the constrained multivariate optimum.

## One constraint: priced tails and the last item

A marginal item of index (m,l), meaning the l-th run of size m, costs m and contributes d_l. The d_l decrease strictly, with d_1=1 and d_l∼1/(2l). At price x>0, the dual correction is xk+G(x), where

    G(x) = Σ_(m,l) (d_l−xm)_+.

For y=d_l/x≥1, sum m through floor y and use r={y}. The contribution is d_l²/(2x)−d_l/2+(x/2)r(1−r). There are Θ(1/x) such l; the omitted square tail divided by x and the sum of the r remainders are both O(1). The partial sum of d_l is exactly δ at its endpoint; Stirling gives (1/2)log(1/x)+O(1). Hence

    G(x) = K/(2x) − (1/4)log(1/x)+O(1).

Choosing x=sqrt(K/(2k)) gives the upper bound with coefficient −1/8. For a lower bound choose x at the threshold where strict-density items d_l/m>x cost at most k but all ties included would cost at least k. Such a threshold exists as accumulated cost increases through the discrete density levels. Take all strict items and then tied items until the next tie would overrun the remaining budget. There is at most one tied layer for a given m, because d_l decreases strictly; all its lower layers were already taken. The remaining cost is less than m of the first omitted item, which is at most 1/x. Fill with length-one runs (their marginal values are positive). This realizes value at least xk+G(x)−1. Strict and non-strict threshold costs are both K/(2x²)+O(x⁻¹ log(1/x)): per l the roundoff is O(d_l/x+1), and d_l=O(1/l). Thus x is comparable to k⁻¹/². The AM–GM inequality on xk+K/(2x) and the expansion of G(x) give the matching lower bound.

## All classes fit the same traffic

Choose a fixed closed directed walk that traverses every quotient edge; it exists by strong connectivity. Let t_i>0 be the visits to i in one lap counting cyclically. Repeating J times, and adjoining fixed paths from a prescribed starting class and to a prescribed ending class, gives a legal word with visit counts J t_i+O(1).

In each class reserve S=A√N log N sites, for a sufficiently large constant A. Use the marginal price x_i=sqrt(K/[2(k_i−S)]) and take its threshold items. Their site cost is k_i−S+O(√N log N), their run count is O(√N log N) (sum floor(d_l/x_i) over l), and their correction is √(2K k_i)−O(log N): the threshold value is K/x_i+O(log N), and taking away S sites shifts its leading square root by O(log N). These constants are uniform when the proportions stay in a compact interior set.

First choose J of order √N log N large enough that its visit counts exceed those preliminary run counts in every class. The constants in the preliminary run bound can be chosen without dependence on A for sufficiently large N because S=o(N). Then take A large enough that the still-unallocated sites exceed the required additional run counts in every class. Add singleton runs for all but one of the missing visits, and spend the remaining sites in one final run. The correction increases as entries are added. These histograms now fit the prescribed legal word exactly; labelled sites can be assigned to its runs in arbitrary prescribed lengths. The one-class upper bound summed over i finishes the estimate.

## Archive transfers

[AMM12592's Stirling error](https://github.com/eliottcassidy2000/math/commit/0ed2c551a9c251fde0c91f3fc583e195fed182ef) motivated retaining the harmonic logarithm behind the main exponential term. [Forced-forest crossing clocks](https://github.com/eliottcassidy2000/math/commit/a719d1fd0ea3f466943fbfe3389dfad921a1a4d2) suggested reserving a small balance budget before committing the local optima. [Ternary ribbon state machines](https://github.com/eliottcassidy2000/math/commit/844706ab1cd3e8372a5010ead563390a55600d16) suggested realizing the shared route through one repeatable physical word rather than matching class counts only formally.
