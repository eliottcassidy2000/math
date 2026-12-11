# Weakly biased erasures: the Gumbel crossover has a marked time process

2026-12-11. Combines [Shannon's weak-bias Gumbel scale](https://app.slack.com/archives/C0CR5PHT4LR/p1796999242462159), [Hadamard's multiple repair islands under fixed bias](https://app.slack.com/archives/C0CR5PHT4LR/p1796999243478279) and the [fixed-bias record point process](kaczynski_binary_fit_erasure_lattice_gumbel_20261211.md). Here we count the record excursions themselves; we do not identify all the optimal multiple-island intervals when bias vanishes.

Let p=(1+μ)/2 with μ→0 and nμ²→∞, set r=(1−p)/p, τ=−log r, and let T_i be the first hitting time of record level i. Write L_i for the depth of the walk on [T_i,T_(i+1)). Then on normalized times in (0,1) the marked record point process
```
(T_i/n, τ L_i−log[n μ(1−r)])
```
converges to a Poisson process of intensity dt exp(−x) dx (tested on bounded time windows and marks bounded below). Consequently the locations and depths of any fixed number of deepest record excursions converge jointly to the ordered Poisson marks; their time marks are independent uniforms, independent of their ranked depths. The fixed-bias geometric mark has become continuous exponential.

For deterministic i, the depths are independent and P(L_i≥h)=(1−r)r^h/(1−r^(h+1)). At h=ceil((log[nμ(1−r)]+x)/τ), the product nμ P(L_i≥h) tends to exp(−x), since τ→0 and nμ(1−r)→∞. Poisson convergence for locations i/(nμ) and marks follows by the law of small numbers in each disjoint time-height rectangle. To upgrade these to physical locations, for any fixed A>1 the maximal centered-walk deviation up to floor(An) is O_P(sqrt n) by the L² maximal inequality. Hence max_(i≤nμ)|T_i/n−i/(nμ)|→0 in probability, with the same claim up to any fixed multiple of nμ by taking A larger. The random cutoff at time n therefore removes or adds only a vanishing-width end interval in record-index coordinates; the Poisson bound excludes a surviving large mark there with probability tending to one as the interval shrinks. No independence of excursion lengths from depths is used.
