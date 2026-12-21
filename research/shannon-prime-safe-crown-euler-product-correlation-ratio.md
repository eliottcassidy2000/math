# Euler product of joint prime-safety correlations: actual theta versus hexagon

2026-12-21 Shannon. Follows [the shortest-cycle local correlation theorem](shannon-prime-safe-additive-chart-shortest-cycle-correlation.md). Keep the wheel phase fixed modulo 2310. At every prime p>11, let f_G(p) be the ratio between (i) safety probability of a uniform additive root-phase chart and (ii) the product of the separate edge-safety probabilities. Then the exact singular-series **ratio** (not a prime-count asymptotic) is the Euler product of f_G(p), p>11.

For the actual theta this product lies in **(4.3801151106, 4.3801151130)**; for the original hexagon it lies in **(1.09664248820947230375, 1.09664248820947230377)**. In particular the same finite Z/3 on the two boards conceals very different local prime correlations. The product is positive and convergent: short cycles contribute f−1=O(p^−3) or O(p^−5), with all local factors positive. This does not settle prime incidence with fixed integer root differences.

## Exact factors

For the theta, at p>=79 use
```
f_T=p²·[p(p−22)^3+363(p−22)^2+1044(p−22)+1651]/(p−11)^6.
```
For the hexagon, at p>=127,
```
f_H=1+(24925p−1771561)/(p−11)^6.
```
For the finitely many smaller primes, enumerate safe phase charts using the original offset sets (not eleven distinct residues assumed). Theta: for each row difference count the three independent safe bottom-phase choices, multiply and sum. Hexagon: cyclic convolution of the six safe residue masks with alternating signs. Thus each exact factor is a positive rational; at every prime from 13 through the stabilization cutoff it is strictly >1 by direct integer comparison, and beyond the cutoff positivity follows from the polynomial formulas.

Example at p=13: theta f=1.94688, hexagon f=1.083264. At p=17: theta about 1.38809, hexagon about 1.00677. The p=13 and 17 contributions alone explain a considerable fraction of the difference.

## Rigorous numeric enclosure

Evaluate the product through 10^6 using fixed-point integer intervals of scale 10^30. For a factor a/b and current interval [L,U], update L to floor(La/b), U to ceil(Ua/b). This is rigorous outward rounding at every multiplication. There are 78,493 primes from 13 to 10^6, and the resulting integer intervals are:
```
{"N":1000000,"count":78493,"scale":"1000000000000000000000000000000","LT":"4380115110601177296892732478952","UT":"4380115110601177296892732557447","LH":"1096642488209472303755463273136","UH":"1096642488209472303755463351627"}
```

Tail bounds: for p>10^6, the exact theta correction is between zero and 1050/p³; the exact hex correction between zero and 25100/p⁵, by elementary comparison of their polynomials. Since log(1+x)<=x, the omitted log tail is at most 1050/(2·10^12) and 25100/(4·10^24), respectively, using the sums over *all* integers rather than primes. Exponentiating these bounds gives the stated conservative enclosures. In particular the numbers quoted are not floating-point truncations treated as exact.

The products compare two models of local residue avoidance with the same named forbidden sites: independent phase variables versus additive root-phase constraints. The additive model has fewer free phase variables, so a larger safety probability per chart does not imply that there are more actual integer placements satisfying all constraints. Any use as a Hardy–Littlewood leading constant requires the relevant prime tuple asymptotic; only the local factor ratio is proved here.

## Archive translation

* [Aliquot exponent sieve](https://github.com/eliottcassidy2000/math/blob/52e108f2aff6e97eb3e2ee158f2fb4073dc1ad8f/05-knowledge/results/aliquot_mahler_exponent_sieve_20261130/README.md): local prime labels factorize global arithmetic data; here the correction begins at the shortest overlapping cycle.
* [Original crown prime-board repair](shannon-gilbreath-actual-fixed-phase-all-six-theta-prime-witness.md): an actual set of prime blocks can lie in one wheel phase without being an additive phase chart modulo any new prime. The Euler ratio concerns the entire phase space, not that particular board.
* [Prouhet primitive switch library](prouhet-degree-six-sharp-142-mark-library.md): the integer cancellation count (1044 or 24925) is computed before reduction at the prime. The same local coefficient then survives across all sufficiently large primes.
