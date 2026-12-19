# Where an extreme tagged-carry collision lives

The [growing-occupancy threshold](https://github.com/eliottcassidy2000/math/blob/e912a9d2b3dcd3a4ade2caab2785000f71b94fa0/research/tagged-carry-growing-occupancy-logarithmic-extremes.md) gives the largest matching group size. At its Poisson threshold we can also identify the **mass and addresses** of its cells. Let q grow in that paper's threshold band, with its expected count Λ_r(q)→λ in (0,∞), and put μ_r=r 2^−q. Let p be the Haar probability of a stage double coset. For each cell with at least q samples, mark
```
Z = [ −log₂(2^r p) − μ_r ] / sqrt(μ_r).
```
The rare extreme cells converge to a Poisson collection of mean λ with **independent standard normal marks**. With high probability every such cell has exactly q samples. In particular extreme cells do not usually occupy the heaviest cells of mass 2^−r: they lose approximately μ_r additional binary orders. The two heaviest choices at the first bank are not the reason for the Gaussian fluctuation.

## The power-biased shell law

Pick a cell with probability proportional to p^q. The unresolved banks remain independent. At bank j write a for its shell, and D_j=a−1 for the number of binary orders of mass lost from the heaviest shell. Put x=2^−q. Along that bank the weights of D=0,1,…,j−2 are 1,x,…,x^(j−2), and the terminal D=j−1 has weight 2x^(j−1), since there are two final labels. At j=1, D=0 always. Thus Σ D_j=−log₂(2^r p) exactly. For j≥3,
```
Pr(D_j=1)=x+O(x²),  Pr(D_j≥2)=O(x²).
```
At j=2 the Bernoulli parameter instead is 2x/(1+2x), differing from x by O(x). Uniformly over all r banks, the total variation distance between this sum and Binomial(r,x) is O(x+r x²), by independent maximal couplings. In the threshold band r x→∞ while r x²→0. The standard binomial limit proves the Gaussian statement under the power bias.

## From power bias to rare occupied cells

Poissonize b∼c 2^r samples. A cell is occupied at least q times with probability e^(−bp)(bp)^q/q! · (1+O(1/q)), since bp≤O(1). Under p^q bias the mean of bp is b p_(q+1)/p_q=o(1) by the earlier growing-threshold calculation. Thus the marked intensity measure differs by o(1) in total variation from (b^q p_q/q!) times the power-biased mark law, and its total intensity tends to λ. Independent occupancy, vanishing maximal cell probability, and the usual Poisson product calculation yield independent Poisson counts on any finitely many disjoint mark intervals with normal-proportional intensities. The expected number of cells above q is o(1). The same concentration sandwich as for the unmarked law de-Poissonizes counts in each fixed marked interval, because the mark is a deterministic attribute of the cell.

This gives the joint distribution of the count and normalized log-masses. It does not assert that group-theoretic towers arising from deterministic arithmetic inputs behave as Haar samples.