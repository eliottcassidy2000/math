# Growing collision order in the tagged carry occupancy model

The [fixed-order birthday laws](https://github.com/eliottcassidy2000/math/blob/fb24269e251c1c644e63c2c125d24b1fe319ad69/research/tagged-carry-all-collision-orders-and-occupancy-thresholds.md) cover a prescribed q. At a denser scale let b draws hit r unresolved banks, with c_r=b/2^r tending to c in (0,infinity). Let Z_r be the largest number of draws in any single stage double coset. Then
```
Z_r = log_2 r - log_2[(log_2 r) log(log_2 r)] + O_P(1).
```
The outer log is base two, and the inside unmarked log is natural. A sharper lattice law uses the deterministic quantity
```
Lambda_r(q) = 2 c_r^q exp(r 2^(-q))/q!.
```
For integer q in the band given by the center of the displayed scale plus O(1), if Lambda_r(q)->lambda in (0,infinity), the number of cells with at least q draws tends to Poisson(lambda). With high probability Z_r is q−1 or q, with limiting masses exp(−lambda) and 1−exp(−lambda). If Lambda_r(q) tends to zero or infinity, then Pr(Z_r<q) tends to one or zero respectively. In particular q_r=max{q>=1:Lambda_r(q)>=1} lies in that band, and Z_r belongs to {q_r−1,q_r,q_r+1} with probability tending to one. This is not a continuous Gumbel approximation.

## The growing-q calculation

A bank with j unresolved levels has probabilities 2^(-1),...,2^(-j),2^(-j). Thus the largest r-bank cell probability is 2^(-r), and the q-th power sum p_q obeys
```
b^q p_q = c_r^q (1−2^(-q))^(-r) prod_(j<=r)[1+(2^q−2)2^(-qj)].
```
The product is 2+O(2^(-q)): the first bank contributes 2−2^(1−q), and the total remainder in the logarithm over all further banks is O(2^(-q)). In the stated band q grows like log_2 r and r 4^(-q)=o(1). Therefore b^q p_q/q! = (1+o(1)) Lambda_r(q), uniformly for bounded shifts of the band center. Also
```
b p_(q+1) / p_q = (1+o(1)) c_r exp(−r 2^(-q-1)) = o(1).
```
Here r 2^(-q) grows like (log r)(log log r) in the whole band.

For a Poisson number of draws with mean b, the occupancies of cells are independent Poisson variables with means u_i=b p_i <= c_r. In a cell the probability of at least q is e^(-u_i)u_i^q/q! times 1+O(c_r/q), uniformly over all cells. Replacing e^(-u_i) by 1 in the sum has relative error at most b p_(q+1)/p_q=o(1). The largest such Bernoulli probability is o(1), so if its total mean converges finitely the product of probability generating functions tends to the Poisson generating function. If the summed mean diverges, the no-hit probability is at most its negative exponential. The zero-mean case is Markov's inequality.

Return to exactly b draws by sandwiching with Poisson sample counts of means b(1±2^(-r/4)). Their concentrations straddle b with probability tending to one, and the occupancy counts above q are monotone in the number of draws. These perturbations multiply the displayed asymptotic means by 1+o(1).

Finally, log(q!)=q log q−q+O(log q), so balancing r 2^(-q) with q log q gives the stated band. The quotient Lambda_r(q+1)/Lambda_r(q)=c_r/(q+1) exp(−r 2^(-q-1)) tends rapidly to zero throughout that band. If Lambda_r(q) has a positive finite limit, the adjacent thresholds thus have divergent and vanishing means. The same ratio proves the three-point uniform bracket around q_r, for which Lambda_r(q_r)>=1>Lambda_r(q_r+1).

At fixed q, events are controlled by the distinct shell count 2^q−1. At growing q the exponentially small difference from 2^q still matters: raising the ratio to r turns it into exp(r 2^(-q)), which offsets q!. A uniform effective cell count would miss this regime.
