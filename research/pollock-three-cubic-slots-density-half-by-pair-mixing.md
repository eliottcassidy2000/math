# Three cubic slots suffice above density one half over large-prime CRT

For any fixed density rho>1/2, every periodic bank of density at least rho supplies **three distinct** indices representing every prescribed cubic residue modulo arbitrary products of powers of sufficiently large primes. The admissible prime cutoff depends on rho. Here the cubic can be any of the five figurate families. This improves the density >2/3 required by a union bound on the [exact three-slot marginal law](https://github.com/eliottcassidy2000/math/commit/d317142c6a492f6df33978f151eec2b5e9c52683). It is a congruence theorem, not a positive-height bound or a claimed sharp density. In contrast, no density less than one suffices for [two slots over arbitrarily many primes](https://github.com/eliottcassidy2000/math/commit/9f059d9cdae6b2ee1a010dc293090de55d1d06c2).

The upgrade uses [Euclid’s pair-mixing inequality for six marked slots](https://github.com/eliottcassidy2000/math/commit/b3c7faa2e5f022946e3798784d52eef4a493f9fe) but requires a separate check: the three-slot law has a real exceptional-fiber adjustment and some third coordinates are critical, so neither uniform perturbations nor automatically uniform pair lifts can be assumed.

## 1. The corrected pair operator remains close to independence

Use the preceding three-slot law at p, with density factor 1+h(x)+h(y)+h(z) on good triples. Write K for the uncorrected two-pin operator on uniform physical inputs, and P for averaging. We already have ||K−P||₂→₂=O(p^−1/2), ||h||₂=O(p^−1/2), and ||h||∞=O(1), the last bound also on exceptional x. The corrected pair operator is
```text
K* = K + diag(h)K + K diag(h) + L_h ,
```
where L_h contains the contribution from h(z). The two diagonal terms have norm O(p^−1/2) by replacing K by P and bounding the error using ||h||∞; for the constant part, ||diag(h)P||=||h||₂. For L_h the absolute row sums and column sums are at most 3 E|h(z)|: pinning x,z leaves at most three choices of y, with the normalized surface weighting. The Schur bound gives the same O(p^−1/2) norm. Hence ||K*−P||₂→₂=O(p^−1/2), *even with the exceptional values retained*.

## 2. Lift the pair law, including the critical third digit

At a prime power the one-pin Jacobian proof already ensures exact uniform marginals. On a root triple with third index regular, the lifted pair of first and second coordinates is uniform on the product of their two lift classes; the third lift is the unique Hensel solution. Therefore this subkernel is just the lifted root pair kernel. The part with critical third coordinate has normalized row and column sums O(1/p) at the root: the third coordinate has at most two critical values, and for a fixed first or second coordinate each such choice leaves at most three solutions. The correction factor is bounded absolutely. The uniform one-pin lift keeps those same row and column bounds at every exponent. Remove and restore the critical subkernel by the Schur bound. At all powers the corrected pair operator therefore differs from the independent product projection by O(p^−1/2), with a constant independent of the exponent and target.

Across CRT the exact marginals let us decompose the product L² space into tensor summands, constants or mean-zero at each prime. On any summand with at least one mean-zero component, the product operator has norm at most the **largest** of the local nonconstant bounds: all other factors are contractions. No factor proportional to the number of distinct primes is incurred. Independent extension to a common period of the bank also preserves this estimate.

## 3. A miss-count contradiction at density just above half

Let q=1−rho be the omitted fraction of the bank and W the number of misses in a random joint triple. Uniform marginals give E W=3q. If every triple misses the bank, W ranges from 1 to 3 and binom(W,2)≤3(W−1)/2. Pair mixing bounds its expected pair term below by 3(q²−epsilon q(1−q)), where epsilon is the CRT nonconstant operator norm. Consequently a bad bank must satisfy
```text
(1−q)(1−2q) ≤ 2 epsilon q (1−q).
```
This contradicts q<1/2 for all sufficiently small epsilon. The probability of a triple entirely in the bank is therefore positive. Use separate period blocks to enforce distinct positive indices.

For O one may still include powers of 2 and 3, and for T/D powers of 3: the uniform-output local constructions for three slots have exactly independent two-coordinate marginals there. The argument is an exact finite-group reflected-target transfer in the spirit of [Erdős #361](https://arxiv.org/html/2612.28414v1), with the prime-power pair glue checked rather than assumed.
