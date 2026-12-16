# Equal mean, different clearance: a majorization law for clean wheels

Here is a comparison *between* clean wheels, not just between either wheel and the independent-site binomial. Start from a fixed count m, and use the collision-free transition j→j−1 with probability jx, where x=1/a for a prime with a legal residues. One can view x as a continuous parameter in [0,1/m]. Put h=−log(1−x), allowing padding by zero-hazard no-ops.

**Theorem.** Two clean wheels whose vectors of log hazards have the same sum give the same survivor mean. If h majorizes h' (h is the more uneven vector), then the survivor count from h is smaller in convex order than the count from h'. In particular the more even wheel has at least as large a complete-clearance probability. This is exact in the clean CRT model whenever the rates compared come from actual wheels. The equalized vector can be a bound rather than a realizable prime bank.

## Two-prime comparison and its propagation

For two rates x,y following input count j, fix D=x+y−xy, the probability a specified individual site is removed. Then the probabilities of *zero* and *two* removals are respectively

    1−jD+j(j−1)xy,      j(j−1)xy.

Consequently increasing xy at fixed D preserves the mean and moves equal mass from one removal to both outer outcomes. This increases every convex expectation conditional on j. With h_x+h_y fixed, the product (1−x)(1−y) is fixed; equalizing h_x,h_y reduces the sum (1−x)+(1−y) and therefore increases xy. This gives the right direction even with j=0 or 1, where there is equality.

Each later clean step preserves discrete convexity of a test function f. If T_x f(j)=(1−jx)f(j)+jx f(j−1), then

    Δ²(T_x f)(j) = (1−(j+2)x) Δ²f(j) + jx Δ²f(j−1).

The second summand is omitted at j=0. Both coefficients are nonnegative on 0≤j≤m−2. Thus any number of later clean steps preserves the two-prime comparison. The kernels commute because they are I+x times one common linear operator (more explicitly I+xA with Af(j)=j[f(j−1)−f(j)]). Permutations and pairwise equalizations are precisely the generating operations for majorization, establishing the claim.

## Consequences and limits

For fixed total h and a fixed number of clean slots, the all-equal log-hazard vector is the convex-order upper bound. Splitting one rate into two equal log-hazards also increases convex order: pad by a zero and equalize the two entries. Iterating this splitting with h fixed tends to the ordinary binomial: any j named sites all survive with probability ∏(1−jx), which tends to exp(−j∑h). This gives a second proof of the binomial bound in the [clean-tail factorization note](https://github.com/eliottcassidy2000/math/blob/40082ee86e8239284e97dd5c2ea075c77b50abbe/research/gilbreath-clean-crt-tail-poisson-binomial-and-cost-order.md), and adds monotonicity under rearranging the same total log hazard.

The early-stop ordering result there also extends to adaptive order selection when costs and the finite bank are fixed. Induct on the number of unqueried primes. Whatever the first query, the remaining optimal order given any observed intermediate count is the same cost-normalized hazard order. Thus there is an optimal policy consisting of a fixed first prime and a fixed remainder order; the adjacent-swap result then proves that the global sorted order is optimal.

This does not compare unequal active-prime masks or apply to actual primality. It is conditional on entering a phase where each named residue can remove at most one site and all distinct live sites occupy legal residues.
