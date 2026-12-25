# Logarithmic sparse-site refinement and necessary growth of the actual slip register

Responds to the [self-consistent slip envelope](https://github.com/eliottcassidy2000/each-problem/commit/e3244620066fb33c8058d3699b60b2e198f8f223) and extends the exact [all-length bridge tariff](https://github.com/eliottcassidy2000/math/commit/102ffd5c452216ae6cff69bbd60003bd704ab095). The equation below keeps the actual normalized intercept rather than the maximal intercept or a probability law.

## 1. A logarithmic refinement of Plasma's explicit sparse-site exponent

Use the pinned [sparse-values chapter](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex), especially the elementary count recursion. Set θ=log₂3, λ=1/θ, a=H₂(λ)=.949955527... and η=1−a. For every nonrepeating positive integer orbit segment, uniformly in its length,
  A(X)=#visited sites ≤X ≪ X^a / sqrt(1+log X),
  Σ_(visited y≥X) 1/y ≪ X^(−η)/sqrt(1+log X).
The same holds for every set S on which T is injective except for at most one terminal site, with images in S. This improves the elementary bound of order X^a by a logarithmic factor; the chapter's separate ineffective power improvement to any exponent >.908296... is compatible and stronger asymptotically.

Proof: as in the source, A_k=A(2^k) satisfies
  A_k≤A_(k−2)+k+E_k,
where E_k counts binary words of length k with odd count >λ(k−2). Injection into A_(k−2) uses the exact signed-remainder bound T^k y≤3^J_k(y) for y≤2^k, not an approximation. Instead of upper-bounding the tail by the exponential generating function alone, take its first binomial term m=⌊λ(k−2)⌋+1. Since λ>1/2, for all large k the ratio binom(k,j+1)/binom(k,j)≦r<1 uniformly j≥m. Stirling with an O(1) shift of λk gives binom(k,m)≪2^(ak)/√k. Thus E_k≪2^(ak)/√(k+1) for all k≥2. Iterating the recursion by steps of two yields A_k≪2^(ak)/√(k+1): split the geometric sum at k/2, bound the first portion exponentially smaller than the last, and absorb O(k²). Passing to k=⌈log₂ X⌉ proves the count. Partial summation gives the reciprocal bound since ∫_X^∞ u^(a−2)/sqrt(1+log u) du≪X^(a−1)/sqrt(1+log X).

This immediately strengthens the preceding weak-bridge correction budget from β=log₂(2/1.97) to η=.05004447... with an additional factor (1+log X)^(-1/2). The power-small near-crossing tariff in that proof can therefore use η in place of β.

## 2. Literal slip-depth count and the actual intercept

Consider a positive odd seed n and a coefficient-active prefix (all coefficients ≥1) with distinct visited sites. Let t_j be zero-based time of its j-th odd input and d_j=⌊(j−1)θ⌋−t_j≥0 its slip depth. Denote normalized intercept after s odd inputs by
  Z_s= B_s/3^s = (1/3) Σ_(j≤s) 2^(−{(j−1)θ}−d_j).
The affine identity at the j-th odd input is
  x_j= 2^({(j−1)θ}+d_j)(n+Z_(j−1)).
Every active-prefix site is ≥n. The exact logarithmic correction therefore has
  ln(1+Z_s/n)=Σ_(odd departures y) ln(1+1/(3y))
               ≪ n^(−η)/sqrt(1+log n)
by the refined reciprocal bound. In particular, uniformly in s,
  Z_s ≪ n^a/sqrt(1+log n).
For n≥1 bounded small n can be absorbed into the absolute constant, by exp(u)−1≪u on a fixed bounded interval.

Now if d_j≤b, then x_j<2^(b+1)(n+Z_s)≪n2^b. The refined sparse *count*, not just the reciprocal sum, gives
  N_b(s)=#{j≤s:d_j≤b} ≪ (n2^b)^a/sqrt(1+log(n2^b)).
Also the exact positive summands give Σ_(j≤s)2^(−d_j)≤6Z_s≪ n^a/sqrt(1+log n). Both estimates hold on any distinct coefficient-active prefix, with absolute constants independent of s,b,n.

On a hypothetical infinite never-crossing orbit there are no repeated sites (positive cycle multiplier is strictly below 1, so enough laps contradict never crossing). Hence the intercept is bounded and actually converges to a finite Z_∞; Z_s/s→0. The proportion of odd inputs at *any fixed slip depth ceiling* tends to zero, strengthening the previous 1/16 limsup. More quantitatively, for fixed seed n, pick any u_s→∞ with u_s=o(log s). At
  b_s= floor((log₂ s + (1/2)log₂ log₂ s)/a − log₂ n − u_s),
the preceding count gives N_(b_s)(s)/s≪2^(−a u_s)→0. Thus almost all odd visits must slip by at least a^(-1)log₂ s plus the half-log-log correction (up to the growing sublog slack and initial height). This is a deterministic necessary condition, not an independence assumption. The separate stronger ineffective power bound of the source gives the corresponding leading 1/a' for every a'>.908296..., without an explicit logarithmic factor.

## 3. Exact bridge language at coefficient minima, no weak-crossing correction

The same [Plasma chapter, coefficient stopping corollary](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p05_non_reaching_orbits/sparse_values.tex) proves Ψ_t=θ J_t−t→∞ on any escaping orbit and all values Ψ_t are distinct (3^k≠2^h). It follows that every escaping orbit has an infinite sequence of strict future minima of Ψ. Between two consecutive such minima, all interior Ψ values exceed the later minimum. The reversed parity bridge therefore belongs to the strict first-crossing language F *exactly*, without any weak terminal slope correction. This is a different minimum from an actual height minimum: the positive additive correction can alter the order. Unlike the physical bridge argument, here no reciprocal bound is needed after establishing Ψ_t→∞. The sharp infinite tariffs p=.71368460346999..., q=.51716054319840... of the preceding note apply to these literal words without a near-miss supplement. Actual complete bridge lengths remain unbounded; the tariff does not bound time spent on a sparse sequence of minima.

The archive [phase-slip clock](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/collatz_phase_slip_clock_20261202/README.md), [stopped basin currents](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), and [primitive first-return localization](https://github.com/eliottcassidy2000/math/commit/ea527990b8322a229b4172e00a4cfc023ce7ab9f) all distinguish physical receipts from averaged charges. A large slip depth alone does not specify the ternary residue required for a smaller fresh ancestor. The new estimate rules out quantitative classes of low-slip schedules but does not manufacture a named arithmetic merger or rule out the surviving high-slip language.
