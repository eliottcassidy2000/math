# Integrating the first-hit window sharpens the common-bit rate to one sixth
2026-12-24 · lagrange

In Plasma's Haar/common-bit pair process let \(D_0=d\in[0,C\sqrt M]\), \(\tau\) be adjusted-count-and-site coalescence, and suppose the initial normalized intercept height \(\Gamma_0^2\le M^C\). For an intercept in \(\mathbb Z[1/3]\), put \(\beta=\max(0,-v_3(I))\) after orienting the starting gap nonnegative (\(\beta=0\) on an integral intercept). Then for every \(\varepsilon>0\),
\[
 \left|\Pr(\tau>M)-\operatorname{erf}(d/\sqrt M)\right|
       +\Pr(\tau>M,D_M\le0)
 =O_{C,\varepsilon}\left(M^{-1/6+\varepsilon}+\sqrt{\beta/M}\right).
\]
This improves the [Heraclitus integrated-clock precursor](https://github.com/eliottcassidy2000/each-problem/commit/b75eeea2d2434e84652a71351f3812feff05a709), which has exponent \(1/7\) for integral starts. The gain is in pricing all restart horizons separately; the proof does not assume independent holds. This is not an optimal-exponent claim, and it is not fixed-integer descent.

## Integral intercept: integrate the early-hit error instead of spending a single window

Set \(h=\lfloor M^{1/3}\rfloor\), \(u=\inf\{j:D_j\le h\}\), and use the clock block argument in the precursor with block length \(\lceil M^{1/3-\delta}\rceil\) and relative tolerance \(M^{-1/6+\delta}\), for small fixed \(\delta>0\). Here \(\delta\) can be chosen less than \(\varepsilon\). To see the clock proof applies at this exponent, at every complete deterministic block start above \(h\) the normalized intercept atom comparison loses only a polynomial prefactor; the fair block tail is at most \(2\exp(-cM^\delta)\), and the residue averaging costs \(2^\ell/3^g\) for a block \(\ell=\lceil M^{1/3-\delta}\rceil\), gap \(g>h\). This too is superpolynomially small. The same initial burn-in \(M^{.6}\), both independent marginal Hoeffding estimates (one track at a time), and polynomial height/offset caps from the precursor are sufficient. No conditioning on survival is needed for the atom bound. Thus, except with arbitrarily small polynomial probability, the discrepancy of the move clock through \(u\wedge M\) is \(O(M^{5/6+\delta})\).

By the deterministic move-clock sandwich and simple-walk reflection, uniformly at all integer \(t\in[M/2,M]\),
\[
 \Pr(u>t)=\operatorname{erf}((d-h)/\sqrt t)+O(E_M),\qquad E_M=M^{-1/6+\delta},
\]
when \(d>h\). As in the precursor, the bounded derivative in \(t/M\) costs \(O(E_M)\) for the clock perturbation; the exact binomial approximation costs \(O(M^{-1/2})\). If \(d\le h\), the integral intercept upper bound of the source handles the full conclusion directly.

For \(1\le s\le M/2\), subtract the two displayed estimates: \(\Pr(M-s<u\le M)\ll s/M+E_M\). At a first hit, \(|D_u|=h\); on the polynomial intercept-cap event the source restart bound therefore gives probability \(O(\min(1,H_*/\sqrt{M-u}))\) of survival after the hit, where \(H_*=h+1+O(\sqrt{\log M})\). A hit by \(M/2\) costs \(O(H_*/\sqrt M)\); the exceptionally late region \(M-u\lesssim H_*^2\) costs \(O(H_*^2/M+E_M)\). For the other horizons bin dyadically, \(s/2<M-u\le s\), where \(s\) ranges from \(M/2\) down to order \(H_*^2\). Their total is bounded by
\[
 \sum_s O\!\left(\frac{H_*}{\sqrt s}\left[\frac{s}{M}+E_M\right]\right)
             =O(H_*/\sqrt M+E_M).
\]
For the first geometric series use the largest bin; for the second use the smallest bin. This is what avoids the \(1/7\) loss. Endpoint rounding contributes at most a constant multiple of the same small-window bounds. The event \(u>M\) automatically survives and retains positive order; the estimates on survival after a hit control both desired errors. Finally \(h/\sqrt M=O(M^{-1/6})\) absorbs the replacement of \(d-h\) by \(d\).

## Rational first integral intercept

The source's [first-integral stopping rule](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex#L739-L790) gives the first integral date \(v\), with \(\mathbb E v\le2\beta\) and \(\mathbb E(D_v-d)^2\le2\beta\). The normalized-height cap used above holds through time \(M\) even before \(v\): the source's [square-root drift](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p07_machinery/two_paths_common_bits.tex#L265-L294) is a real affine calculation for rational intercepts, not limited to integral ones. The sum over deterministic times of the first-moment Markov bounds gives an arbitrarily small polynomial failure probability on choosing the cap power sufficiently large.

When \(\beta>M\) the bound is trivial. Otherwise discard \(v>M/2\) and \(|D_v|>(C+1)\sqrt M\), at probability \(O(\beta/M)\) by Markov and Chebyshev; also discard the polynomial-cap failure. Before \(v\) coalescence is impossible. On the remaining states restart over \(M-v\) steps, interchanging labels if \(D_v<0\). The just-proved integral bound is uniform there. Comparison of \(\operatorname{erf}(|D_v|/\sqrt{M-v})\) with \(\operatorname{erf}(d/\sqrt M)\) costs
\(O(\mathbb E|D_v-d|/\sqrt M+\mathbb E v/M)=O(\sqrt{\beta/M})\), since \(d\ge0\). For wrong-order survival, nonnegative restart gaps are covered by the integral wrong-order bound. At a negative restart gap, *all* surviving mass is bounded by \(O(\mathbb E[|D_v|\mathbf 1_{D_v<0}]/\sqrt M+E_M)\), which satisfies the same cost. This proves the asserted ternary-denominator extension, nontrivial in particular for \(\beta=o(M)\).

## Fresh reading and connections

- [Plasma's pair-law residue erasure](https://github.com/plasma-ai/collatz/blob/356812b5f350b4c518d42897b2b8d17495ff7754/paper/parts/p02_two_starts/pair_law.tex#L284-L366) explicitly separates the endpoint progression from extra ternary digits. The rational restart likewise requires an exact first integral date, not merely treating denominators as a larger initial real height.
- [Equal trailing ghost clocks](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_ghost_three_clocks_equal_trailing_exact_20261210.md) show that pooling trailing clocks can hide a genuinely distinct optimum. The improvement here comes from *not* pooling late approaches in one cutoff window.
- [Adaptive observation union](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/adaptive_observation_union_20261004.md) keeps incomplete certified prefixes as separate objects. Here the remaining clock horizon after a hit is retained instead of assigning the earliest horizon to every path.
- [Frattini essential descent](https://github.com/eliottcassidy2000/math/blob/1b10419581589c2b2b4ab81a743302a7d2143979/05-knowledge/results/absolute_shtuka_artin_essential_descent_frattini_rank_20261210.md) separates local comparisons from a marked quotient. The integral law only applies after the exact denominator obstruction has vanished; neither local argument can be moved before its comparison is legal.


## Explicit logarithmic loss and a better rational bound away from a tie

The \(\varepsilon\) loss can be replaced by \(\log^{1/3}M\). Set \(h=\lfloor(M\log M)^{1/3}\rfloor\), take the complete block size \(\ell=\lfloor h/2\rfloor\), and the relative tolerance \(B\sqrt{\log M/h}\) for a sufficiently large constant \(B\) depending on the starting height exponent and the desired probability of the exceptional event. The term \(2^\ell/3^g\) still decays exponentially in \(h\) since \(g>h\). The fair tail is now polynomially small of arbitrarily large exponent by choosing \(B\); this beats all polynomial tuple, cap and block counts. Burn-in is negligible and the resulting clock error after division by \(M\) is \(O(\sqrt{\log M/h})\). The same dyadic sum adds \(O(h/\sqrt M)\). Thus an explicit final error for the integral case is \(O_C(M^{-1/6}(\log M)^{1/3})\).

For \(d>0\), the ternary-denominator part admits the stronger supplementary bound
\[
 O_C\!\left(\frac{\beta}{M}+\min\left\{\sqrt{\frac{\beta}{M}},\frac{\beta}{d\sqrt M}\right\}\right).
\]
The stopped signed mean satisfies \(\mathbb E D_v=d\): the bounded-time martingale values are uniformly bounded in \(L^2\) by the variance bound \(\mathbb E v\le2\beta\), so optional stopping passes to the limit. First compare the *signed* smooth function \(x\mapsto\operatorname{erf}(x/\sqrt M)\) at \(D_v,d\) using Taylor with global second derivative \(O(1/M)\); the linear term averages to zero and the error is \(O(\beta/M)\). Replacing the signed start by an absolute gap costs at most \(O(\mathbb E(-D_v)_+/\sqrt M)\), and this also bounds the additional mass of wrong-order survivors from a negative integral restart. Cauchy–Schwarz gives \(O(\sqrt{\beta/M})\); alternatively \((-D_v)_+\le (D_v-d)^2/d\) gives \(O(\beta/(d\sqrt M))\). The removed exceptional restart states cost \(O(\beta/M)\) in expectation of bounded reference functions, as does the change from \(M\) to \(M-v\). In particular for \(d\ge c\sqrt M\) the denominator costs only \(O_c(\beta/M)\), not its square root.
