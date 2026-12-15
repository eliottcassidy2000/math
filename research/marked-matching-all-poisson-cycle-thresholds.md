# The conditioned matching excursion has a Poisson threshold for every cycle size

The [three-cycle birthday law](https://github.com/eliottcassidy2000/math/blob/de6647d8c305938ca69a31101c870151f66087bb/research/marked-matching-critical-window-poisson-three-cycles.md) is the first entry of an entire hierarchy. Let m→∞, condition on a clean-to-clean excursion with ℓ mixed states, and put L=ℓ−1. Fix r≥3 and suppose
```
L / m^((r−2)/(r−1)) → c in (0,∞).
```
Then the number of r-cycles in the returned partner permutation tends to Poisson with mean
```
lambda_r(c)= (2^(r−1) r^(r−2)/r!) c^(r−1).
```
There are no cycles of length >r with probability 1−o(1). Thus the largest cycle is r with limiting probability 1−exp(−lambda_r) and r−1 otherwise (with probability tending to one, cycles of length r−1 occur). In particular 4-cycles first appear on the m^(2/3) scale with mean (16/3)c³, and 5-cycles on the m^(3/4) scale with mean (50/3)c⁴. The return parity has already reset to fair at every one of these thresholds.

## Reduction preserving the actual switches

For any L=o(m), the [weighted rung-return estimate](https://github.com/eliottcassidy2000/math/blob/7ec928abed329aabe5f231fe527854cb197ac79e/research/marked-matching-longer-excursion-collision-and-mixing-scale.md) bounds departure from mixed rung 1 before the exit by O(L²/m²), conditional on the specified duration. On staying at rung 1 the middle transition has binom(m−2,2) options transposing cross pairs and 4(m−2) options altering the two internal pairs. The chance of the latter anywhere is O(L/m). On the rest the initial two exceptional labels are frozen, and the middle transpositions choose independent uniform unordered edges on the other N=m−2 domain labels. Repeated edges have probability O(L²/N²)=o(1); conditioned on no repeated edge these edges have the law of a uniform L-edge graph on N labeled vertices, with a random order. The two exceptional labels finally get an independent optional transposition, irrelevant for r≥3. Thus the approximation preserves the partners rather than only a cycle count.

## Sparse forest and the Poisson count

Write M=binom(N,2). The expected number of graph cycles is bounded by sum_{q≥3}(N L/M)^q/(2q)=o(1), since requiring q given edges has probability (L)_q/(M)_q≤(L/M)^q. Any component on at least r+1 vertices contains a tree on r+1 vertices. By the labeled-tree count and the same edge inclusion bound, the expected number of these tree witnesses is O_r(L^r/N^(r−1))=o(1) at the stated scale. Thus with high probability the graph is a forest with all components of size at most r.

For each fixed b, count ordered b-tuples of size-r tree components. Their vertex sets must be disjoint, and there are (N)_(br)/(r!)^b choices of ordered sets and (r^(r−2))^b choices of their trees. Require the b(r−1) tree edges and forbid all other edges touching their vertices. The former condition has probability (L)_(b(r−1))/(M)_(b(r−1)); conditioned on it, the chance of any forbidden edge is O_(b,r)(L/N)=o(1). Therefore the b-th factorial moment tends to lambda_r(c)^b. The factorial-moment criterion gives the Poisson law. Applying the same calculation with component size r−1 gives a diverging expectation and second factorial moment asymptotic to its square, so at least one such component exists with probability 1−o(1).

Regardless of the order of tree edges, multiplying their transpositions gives one cycle on the whole tree: every new tree edge links different components of the earlier edges, so it merges their permutation cycles. Disjoint components commute. This turns component sizes into the actual return cycle lengths and proves the conclusions.

Archive bridges: [the reversible multi-cone stencil](https://github.com/eliottcassidy2000/math/blob/bb7b000d06eb8bcd577684b3e9b106a6d1e3718e/research/rule90-dyadic-multiway-one-stencil-inverse.md) separates recovery from the onset of multiway contacts; [the characteristic-three closure factorization](https://github.com/eliottcassidy2000/math/blob/c9e77ae8157a377d468106b405b645c108f9e9dd/research/berggren-characteristic-three-artin-schreier-closure-zeta.md) uses a different cycle dictionary; [Fermat volume sheet lag](https://github.com/eliottcassidy2000/math/blob/bd42650dbc1dcdd8b7dea0ab370e53b49a5eeb0c/research/berggren-all-fermat-factors-volume-lag-inversion-exact-depth.md) is a separate example where the first informative lag depends on the mark. The matching theorem does not transfer a random-graph process to actual primes.
