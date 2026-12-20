# Largest Gallai color classes have a compound-Poisson threshold

In the [Gallai repair palette](https://github.com/eliottcassidy2000/math/blob/b6192c25d402244c246e5017a852d348f3e0e158/research/euler-gallai-color-total-independent-monochrome-limit.md), there are q triangle shores, r pair shores, and one common cross color marker; put N=2q+r+1 and let x log x=N. Count the **internal pair incidences** in each color (the common cross marker counts just once; we do not weight it by the number of cross swaps). Let W be the largest such class. If q/N→α∈[0,1/2], then
```
W/log x → a_α in probability,
K_α(u) = (1−α)(e^u−1)+α(e^(2u)−1),
a_α = K_α'(u_α),  u_α>0 uniquely solves u_α K_α'(u_α)−K_α(u_α)=1.
```
The constants are e=2.71828… for pair shores, 3.60530… at α=1/4, and 4.28488… for pure triangles. Thus a repeated triangle edge affects the maximum at leading order, even though its effect on used-palette counts looks like ordinary occupancy. For α>0, every maximizing color has, to leading order in log x, (1−α)e^(u_α) light items and αe^(2u_α) heavy items of weight two.

## Coupling to independent balls

Use the auxiliary labeled-palette measure: after forgetting labels it gives a uniform admissible partition. From the [palette limit](https://github.com/eliottcassidy2000/math/blob/b6192c25d402244c246e5017a852d348f3e0e158/research/euler-gallai-color-total-independent-monochrome-limit.md), its palette size t is x(1+o(1)) with high probability. Conditional on t, a triangle is monochrome with probability 1/(3t−2); otherwise its repeated color and its singleton color are a uniform ordered distinct pair. Model its three edges by a heavy item (weight two) and a light item (weight one); in the monochrome case put both in the same color.

Start the heavy and light items independently uniform. In a monochrome triangle move the light item to the heavy color. In a nonmonochrome triangle repair only a coincidence of the two items, by assigning a uniformly different light color. This gives exactly the labeled color law. A given bin is affected by a given triangle with probability O(1/t²), because modification is O(1/t) and the construction is color-symmetric. The triangles are independent given t; a union bound over bins and pairs of triangles shows that any bin is affected twice with probability O(q²/t³)=o(1). Thus the entire weighted load vector is within one per bin of independent occupancy, with high probability. There are q heavy items and q+r+1 light items. Forgotten labels, and also the one cross marker, do not change the limiting maximum.

## Extreme-load proof

Conditional on t and uniformly for t/x→1, the one-bin exponential moment at parameter u is exp((K_α(u)+o(1)) log x), for fixed u. The Chernoff bound and the union bound over t bins exclude loads > (a_α+ε)log x because the rate I_α(y)=sup_(u≥0)(uy−K_α(u)) exceeds 1 there.

For the lower bound at any y below a_α but above the mean, Poissonize the light and heavy item totals separately with means the corresponding fixed totals minus their two-thirds powers. With probability tending to one, the fixed-total process can be coupled to include this process by using the same sequence of labeled placements. In the Poissonized process bins are independent. At threshold y choose u with K'_α(u)=y and choose integer light/heavy counts within O(1) of their tilted means (increasing one if necessary to reach the threshold). The Poisson mass formula and Stirling give probability exp(−(I_α(y)+o(1))log x) for that pair at a given bin. Since I_α(y)<1, the expected number of such bins diverges polynomially and independence guarantees at least one with high probability. When α=0 the lower bound may just use the light items, while the same Chernoff upper bound applies. This proves convergence conditional on any t/x→1, and hence under the auxiliary measure.

For the composition statement, the bivariate one-bin rate for scaled counts l,h is
```
l log(l/(1−α))−l+(1−α) + h log(h/α)−h+α.
```
At l+2h≥a_α it is strictly minimized at the stated tilted pair, with value one. Away from any fixed neighborhood of that pair, and at loads at least (a_α−ε)log x for sufficiently small ε, the rate is bounded strictly above one. Bivariate Chernoff bounds on a finite covering of the bounded count region (and a one-bin exponential bound outside it), followed by a union bound, exclude such off-profile candidates. The coupling alters only one light item per bin with high probability, so the same conclusion holds for the actual maximizing colors.

This extends the [Gallai palette count](https://github.com/eliottcassidy2000/math/blob/e5a4aca8aabcde140625f57578e1dfe63c04680e/research/shannon-contingency-fence-gallai-color-census.md) and [monochrome Poisson law](https://github.com/eliottcassidy2000/math/blob/d0cb80a6fb5371f252a692c1418f804b31f03bf3/research/gilbreath-gallai-bell-asymptotic-and-monochrome-poisson-law.md) to an extreme observable. It is an abstract repair-color model, not actual prime adjacency.
