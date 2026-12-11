# Conditional time allocations in long returning Rule 30 words

The [whole-board renewal count](https://github.com/eliottcassidy2000/math/commit/0342252e2ecbe58daf24686b12c1e562b67931e1) distinguishes isolated recurrent phases from serial transport. It also gives the *conditional shape* of a fair long word given return. In the simple-cycle case, time spent in the maximal serial chain has an explicit uniform-simplex law. In the acyclic case there is a different, exact near-fair crossover.

## Serial cycles: Dirichlet time allocation

Fix a horizon P divisible by four. Assume every reachable recurrent component of the activated quotient is a simple cycle, with only one internal bit choice per state, and let J≥1 be the largest number of cyclic components along one activated path. Keep the two bit labels distinct on parallel edges as in the count. Apart from bounded entrance, connector and exit words, a returning history that visits J cycles is described by a finite labeled skeleton and nonnegative integers
```
(u,v,t_1,...,t_J),     u + v + Σ ℓ_i t_i = N−s.
```
Here u is the leading-zero padding, v the additional alternating delay before activation, ℓ_i the ordered cycle lengths, and s the length of the fixed skeleton. Each skeleton is taken after removing complete turns and recording the remaining exit phase or the final residual partial turn; hence the connector record is finite.

For a fixed such skeleton, the normalized vector
```
(u/N, v/N, ℓ_1 t_1/N, ..., ℓ_J t_J/N)
```
converges to Dirichlet(1,...,1), the uniform probability measure on the simplex with J+2 coordinates. To see this, eliminate v. The remaining scaled lattice has mesh volume (product ℓ_i)/N^(J+1) and fills a simplex of volume 1/(J+1)!, so ordinary Riemann sums give both the limit and the number of boards. Skeletons with fewer cycles give lower powers and vanish under conditioning. The limiting skeleton weights are proportional to 1/product ℓ_i, with a separate term for each labeled skeleton; the same simplex law holds given each one. In particular the normalized activation position tends to Beta(2,J). This is a conditional law if such a serial cycle structure occurs, not a claim of any cycle at horizon 256.

## Acyclic horizons: the weak bias profile

Now suppose the activated quotient is acyclic and write A₀ for the number of finite labeled activated closing histories, including the empty one, at a fixed initial phase. The renewal series has leading coefficient 4(1+A₀) for whole-board counts. Each activated history and each of its four initial phase/bit variants contributes one copy of the two-padding composition; the nonactivated terms contribute four copies total. Thus under the fair law conditioned on return as N grows:

- the leading-zero fraction X has the uniform limit on [0,1];
- the probability of activation tends to A₀/(1+A₀), and conditional on activation the labeled finite history is uniform among those variants;
- X is asymptotically independent of these finite-history marks.

At horizon 128 the activation probability is 35,845,439/35,845,440 even though the activated suffix occupies a vanishing fraction of the whole returning word. The count is conditional on return, not on a typical unconditioned fair word.

For iid bias p_N=1/2+θ/N with fixed real θ, the ratio of biased word probability to fair word probability is exp(2θ(2w/N−1)+o(1)), uniformly in the word with w ones. Since the entire middle stretch alternates and the activated suffix is uniformly bounded in length at this fixed horizon, w/N=(1−X)/2+o(1) on returning words other than the zero word, whose conditional mass vanishes. The limiting ratio on a returning word is therefore exp(−2θX). Hence the biased/fair *return-probability* ratio tends to (1−exp(−2θ))/(2θ), continuously interpreted at θ=0. The conditional density of X is proportional to exp(−2θx) on [0,1]; the finite-history marks have the same limit as before, independently of X. This interpolates the critical two-padding regime without treating time-rotated bit labels as independent.

## Archive draws

- [Homometric Ferrers padding fibers](https://github.com/eliottcassidy2000/math/commit/24ef5cbc5b3971563ee0bbd27a516d8c5be94648): keep separate padding coordinates even when they produce the same leading counting coefficient.
- [Multiscale Lonely Runner product limit](https://github.com/eliottcassidy2000/math/commit/9096f040c7fe20c574336cf4e06be809976efc01): identify which rescaled coordinates survive conditioning instead of comparing only total counts.
- [Collatz exponent atlas tilt](https://github.com/eliottcassidy2000/math/commit/b1bcb1b8c300b51bbbc46c8acffe12c0c344617d): use an explicit likelihood ratio to separate a bias in the clock from its finite history.
