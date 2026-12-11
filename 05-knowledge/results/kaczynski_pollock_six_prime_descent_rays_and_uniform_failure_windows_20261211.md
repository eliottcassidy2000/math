# Pollock exact shells: six-prime descent rays and uniform failure in long subintervals

2026-12-11. Combines [Euler's explicit missing shell at d=62](https://app.slack.com/archives/C0CR5PHT4LR/p1797000956565599), [Shannon's 2- and 3-adic primitive tests](https://github.com/eliottcassidy2000/math/commit/1f736e409cf5c75f1c5be0c09e6fda1a02df348a), and the [off-line Clebsch bound applied to this shell](https://github.com/eliottcassidy2000/math/commit/9674794d89af6e10542146245b3767a62e8bda4d). As in those notes, a shell solution means five integers of zero sum and cube sum and square sum 2d; it is not unrestricted Pollock.

## An explicit six-dimensional family

Let P={2,3,7,19,23,47}. Every number
```
d=62 product_(p in P) p^(2 a_p),    a_p≥0 integers,
```
passes all local shell tests but fails integrally. Local solubility is preserved by scaling the supplied local solutions of d=62. Conversely an integral solution must have each coordinate divisible by every odd p in P with a_p>0: for p=3 this is the exact e_3 reduction, and the other four have empty nonzero Bring fibers. For p=2 with a_2>0, v_2(d)≥3 but the primitive dyadic norm has valuation at most one, so all the coordinates are even. Divide by each of these factors as long as its exponent is positive. The process returns an integral solution at d=62, impossible by Euler's certificate. The dyadic descent uses that this seed starts at valuation one.

These distinct explicit failures below X number
```
(1+o(1)) (log(X/62))^6 / (2^6 6! product_(p in P) log p).
```
The count is the lattice-point volume of a fixed six-dimensional simplex enlarged by log(X/62); sandwich by unit cubes to get a relative o(1) error. The same descent applies to any locally soluble missing seed once its dyadic and odd valuations are stripped by the listed rules. It gives deterministic witnesses, independently of the density argument below.

## Uniform local–global separation on subintervals

Put c_loc=(7/16)(7/8)(19/20)(23/24)(47/48), the positive local acceptance density from the six gates. Fix ε>0. In every interval I⊂[1,X] of length H≥X^(2/3+ε), the number of locally soluble d with no integer shell point is
```
(c_loc+o(1)) H,
```
uniformly in I. This strengthens an initial-segment statement to an arbitrary window long compared with the nonline height count, without requiring a short-interval Landau–Ramanujan theorem.

First truncate the local tests at fixed depths at the six primes. The truncated function is periodic, so its density converges uniformly as H→∞. The omitted tail in a window is bounded by the sum over the six primes of H/p^K+1, and tends to zero relative to H by taking K large after H. Thus the acceptance density is c_loc uniformly on all long intervals.

Next the rational-line solutions give only sums of two squares. These have uniform density zero in all windows with H→∞: fix finitely many primes p≡3 mod 4 and forbid v_p(d)=1 for each. This is a periodic upper bound of mean product (1−1/p+1/p²) over those primes. The product tends to zero as the finite set exhausts them by divergence of the reciprocal primes in that progression. First let H grow, then exhaust the primes; no claim about short-interval asymptotics is used. Finally, by the cited Clebsch count, the total number of possible d≤X coming from points off the rational lines is O_η(X^(2/3+η)). This is o(H) for η<ε, uniformly in I. Subtract the two kinds of global hits from the local acceptance count. The off-line bound and the box-to-moment implication remain separate: only shells forced by that exact box mechanism inherit this local–global conclusion.
