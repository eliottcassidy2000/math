# Two positive distance atoms: one rank width is useless in worst-case uniform error, two recover exactly

Apply the [unscaled rank curve](https://github.com/eliottcassidy2000/math/blob/c781f36a7a4105d423d08b8654f8b0e34091f489/research/project11_shifted_rank_unscaled_minimax_and_geometric_widths.md) to a distance law with at most two atoms in (0,1]. Assume the mean μ=F(1) is supplied, where F(h)=E min(h,d) and G(h)=F(h)/h. For this sparse class there is an exact deterministic transition: **one interior read still has minimax uniform G-error 1/2, while two adaptive interior reads reconstruct the distance law exactly**. This is numerical recovery, not a recovery of named common cells.

## Two reads

First read F(μ) and let D=μ−F(μ). If D=0, all mass is at μ: E(d−μ)=0 and E[(μ−d)_+]=0. Otherwise write the atom locations a<μ<b and their weights p,1−p. The moment identity gives
```
D = p(μ−a) = (1−p)(b−μ).
```
Thus μ+D is strictly inside (μ,b). Read F(μ+D); the slope on this gap is 1−p=(F(μ+D)−F(μ))/D. Now a=μ−D/p and b=μ+D/(1−p). Both queries use only the supplied mean and earlier data. If μ=1 the law is already known.

## One read: lower bound for any selection h=h(μ)

Take η>0 small, put δ=η², and choose μ>0 so small that √μ<δ/2 (and 2√μ<1). The single width h, however chosen using the mean, lies in one of three ranges.

* **h≤δμ:** compare δ_μ to the law supported at h and 1 with mean μ. Both give F(h)=h. At width ημ, the first rank is 1; the second is at most η+μ/(1−h).
* **h≥μ/δ:** compare δ_μ to the law on ε and h with mean μ, for ε positive and tending to zero. Both give F(h)=μ. At an intermediate width tending to zero but much greater than ε, the rank of the latter tends to μ/h≤δ while the former is 1.
* **δμ<h<μ/δ:** put p₀=1−√μ. Use laws with first weight p=p₀+e, 0<e≤√μ/2, and atoms a=he/p and b=(μ−he)/(1−p). Our choice of μ ensures 0<a<h<b≤1. All these laws have the supplied mean and F(h)=(1−p₀)h. Compare one at a fixed positive e to another with e tending to zero. At a width between the two first atoms and tending to zero, the former rank is 1, while the latter tends to 1−p₀=√μ.

In all three cases the two actual rank curves can therefore differ by a number approaching 1 while the single-read transcript agrees. Any reconstruction incurs at least half that discrepancy on one of them. Let η tend to zero. The estimator constantly equal to 1/2 gives the matching upper bound. The endpoint comparisons also cover a procedure that never uses its allowed interior query. All adversarial distances are strictly positive; no limiting law with a zero atom is used as an input.
