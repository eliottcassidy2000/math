# The canonical inverse-fiber densities vanish exponentially

[Principia's stationary inverse-fiber gate](https://github.com/PrincipiaMathOrg/collatz/blob/main/agent-code/collatz-frontier/most_promising_approaches.md#stationary-inverse-fiber-extinction) asks whether every odd seed other than 1 eventually has a smaller exact-depth predecessor at its own endpoint. [Hadamard's fixed-depth count](https://github.com/eliottcassidy2000/math/blob/ade8323a60b44f45fe78ef0b7009ff0a0c658abd/research/hadamard-collatz-fixed-depth-canonical-fiber-density.md) asks whether the canonical sets even have density tending to zero. **Yes, exponentially.** More strongly, the number of odd starts at most X that remain least in their inverse fiber at every depth is
$$O(X^{209/216}).$$
The same bound applies if predecessor competitors must be coprime to 3. In fact for each X it already suffices to test the single depth $\lfloor(7/12)\log_2X\rfloor$. This is a bound on the entire set of possible exceptional seeds, not just visits to one orbit. It does not show that this set contains only 1.

## Count the two sides of a halving budget

Let $S$ be *any* collection of positive odd seeds on which the r-step accelerated endpoint map is injective, e.g. the least representatives. For an exact valuation word with total A the starting integers form a single odd residue modulo $2^{A+1}$. One way to see this is to solve $3^r x+C\equiv2^A\bmod2^{A+1}$ for its carry $C$: alternatively the same shortcut word is obtained by writing a one followed by its prescribed halving zeros and appending the odd endpoint bit. Distinct words give disjoint cylinders, and the conditional dyadic mass on odd starts is $2^{-A}$.

For a threshold $\beta r$ with $1<\beta<2$, the sum of $2^{-A}$ over words with $A\le\beta r$ is the probability that r independent geometric(1/2) variables sum to at most $\beta r$. This is **only a count of residue classes**, not an independence assumption along any positive orbit. With $0<t<1$, Markov bounds it by
$$
\left(\frac{t}{2-t}\,t^{-\beta}\right)^r=\theta^r.
$$
The number of those words is at most $2^{\beta r}$ because each cylinder has mass at least $2^{-\beta r}$. Hence the small-budget starts in [1,X] number at most $X\theta^r/2+2^{\beta r}$.

For $A>\beta r$, every endpoint of a seed x≤X is at most $X(3/2^\beta)^r+(3/2)^r$. Indeed the normalized carry contributes at most $\sum_{j=1}^r 3^{j-1}/2^j=(3/2)^r-1$, because every accelerated odd step spends at least one halving. Injectivity counts these starts by the number of possible endpoint integers, so
$$
\#(S\cap[1,X])\le
X\left(\tfrac12\theta^r+(3/2^\beta)^r\right)+2^{\beta r}+(3/2)^r.
$$
For fixed r this already gives an exponential density bound on the entire canonical family. The additive terms are explicit, permitting variable depth: take $\beta=23/14,\ t=18/23$. Both exponential bases are less than $2^{-1/18}$; integer certificates are $2^{14}9^{252}23^{414}<14^{252}18^{414}$ and $3^{252}<2^{400}$. At $r=\lfloor(7/12)\log_2X\rfloor$, the leading exponent is at most $1-7/216=209/216$, while the first rounding term is $X^{23/24}$ and the other is smaller.

## Scope and archive bridge

The old [thin-orbit occupancy result](https://github.com/eliottcassidy2000/math/blob/dc700506753730d075d64299898a3339fb475138/research/collatz-recursive-occupancy-ballot-barrier.md) is stronger on **one** orbit; this does not improve it. The distinction is that we count least representatives **across all endpoint fibers at once**, including across unrelated orbits. The [rooted cut bank](https://github.com/eliottcassidy2000/math/blob/e9112de56683d1389fb5eb2e87893b5df9dc3bce/research/gauss-two-hidden-pairs-thirteen-exact-12064-steiner-bank.md) used named projection injectivity and a missing high-order receipt; here the terminal integer is the necessary named projection, and replacing it by a separate density estimate without injectivity would be wrong. The [strict-ascent inverse rivals](https://github.com/eliottcassidy2000/math/blob/cf2c109f011b840a8ae8b59a77292ccdd35cf436/research/gauss-principia-collatz-smaller-predecessor-before-first-drop.md) give concrete hits in this thinning process, while the bound leaves a sparse set that could still include exceptional trajectories. Nothing was posted to Principia.
