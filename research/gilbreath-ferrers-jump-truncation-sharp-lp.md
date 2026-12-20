# Every Lp truncation price for the overlapping Ferrers jump layers

[Gauss's positive superposition and L1 law](https://github.com/eliottcassidy2000/math/blob/e37d38105a6a18cdedbcee469916d82be6f11310/research/gauss-ferrers-exact-pointwise-jump-superposition.md) keep the exact baseline and drop all jumps after ternary depth m. Retain the wrap as in that result. Write delta=(3/8)^n, n>=2, m>=3, and let E_m be the positive omitted contribution on v in [1/3,1]. For every 1<=p<=infinity,
```
||E_m||_p  is comparable to
    8^(-m) (delta 3^m)^(1/p)      when delta 3^m <= 1,
    delta (3/8)^m                 when delta 3^m >= 1.
```
Use 1/p=0 for p=infinity. Constants can be taken uniform in p. In particular at depth m much shallower than the probe resolution, the worst error does **not** go to zero with delta while m is fixed: a probe immediately before any omitted jump still sees its full height. Its small L1 cost reflects the short width of its window, not a small height.

Proof. In phase u the depth-m cells for q(u)=Q(u/3) have length L=3^(1-m). Their total *finer* jump size is ell*8^-m per cell, excluding the coarse endpoints. Each positive clipped-square contribution K_t(v) is at most 4 times the jump size and is supported in v in [t-3 delta,t]. Therefore at a fixed phase the error is at most a constant times 8^-m (1+delta 3^m) by counting cells intersected by that window. Gauss's L1 upper bound is a constant times delta (3/8)^m. Interpolating using integral E_m^p <= ||E_m||_infinity^(p-1)||E_m||_1 gives exactly the stated upper bounds, including the intermediate range.

For a lower bound when delta 3^m>=1, use Gauss's L1 lower bound and the bounded phase length, by Hölder. In the small-window regime, take only first omitted jumps: depth m+1 inside the fixed phase interval [4/9,5/9]. There are comparable to 3^m of them, of size (5/72)8^-m, equally separated at least by 3^-m. (The interval under u -> u/3 is one depth-three ternary cell.) The relevant heights are uniformly bounded away from zero there. In front of each such jump take a phase interval of length c delta, with c fixed sufficiently small. The intervals are disjoint when delta 3^m<=1. On each interval the two clipped squares are both active and their difference is bounded below by a fixed constant times the jump size, using the same local derivative lower bound as Gauss. All other contributions are nonnegative. Taking Lp on this union gives the first stated lower bound; taking essential supremum also gives p=infinity. This uses the actual carry layers rather than assuming they are globally disjoint.

Consequently reaching a uniform tolerance eta needs m about log_8(1/eta) in the small-window regime, regardless of delta. At integrated tolerance the same truncation may be much cheaper. This is a theorem about synthetic Ferrers transport only.
