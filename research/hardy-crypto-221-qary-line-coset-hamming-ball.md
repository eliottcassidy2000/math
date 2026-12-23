# q-ary line / Hamming-ball spectrum: exact named observation threshold

Cyclic 33/223 · 000221. Source [abstract and stated scope](https://github.com/anthropics/crypto-notes/blob/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000221-quantum-oracle-polynomial-speedup/tex/intro.tex) reviewed at high level. The active research is independent finite incidence geometry; no eavesdropping, random-oracle simulation, security-game techniques, or attack development. It extends Shannon and Kaczynski's binary parity-coset calculations to q-option named boards.

Let w∈F_q^N have nonzero support of size d≥1, W=<w>. For 0≤T≤N, let B_T be vectors of Hamming weight at most T. Define M_q(d,T)=max_z |(z+W)∩B_T|. Then
```
M_q(d,T)=q                              if T≥d,
M_q(d,T)=min(q, floor(d/(d−T)))          if 0≤T<d.
```
In particular a whole affine line fits inside a radius-T Hamming ball iff T≥d−floor(d/q). The first radius that holds k points (1≤k≤q) is d−floor(d/k). For q=2 the whole-line radius is ceil(d/2), the binary parity figure. For q=3 it is ceil(2d/3); e.g. d=8 gives 6 rather than binary4. The staircase at d=27 for q=5 first reaches 2,3,4,5 points at 14,18,21,22.

Proof. Outside support(w) all points have identical coordinates; making them zero never diminishes the intersection and shows we can optimize on d sites. The weight of z+λ w is d−n_λ, where n_λ=# {i: −z_i/w_i=λ}. These q occupancies are arbitrary nonnegative integers summing to d. For T<d a valid λ must have n_λ≥d−T, so their count is at most floor(d/(d−T)) and cannot exceed q. Assign d−T sites to each of the desired number of categories, and distribute the remainder arbitrarily. This realizes the upper bound. At T≥d all q points fit. The equivalences follow by inversion.

## Cartesian product across disjoint supports
For a register spanned by h vectors with disjoint supports d_i, a coset's entire weight enumerator is
```
Π_i Σ_(λ∈F_q) z^(d_i−n_{i,λ}),
```
with any fixed outside-support weight adjusting the degree. Each occupancy vector sums to d_i and can be chosen independently. Maximizing the sum of coefficients through T over these finitely many independent compositions gives the exact joint incidence spectrum, not the product of separate one-register maxima. The exact radius containing the entire joint coset is Σ_i (d_i−floor(d_i/q)), since the maximum over a product is a sum of independent maxima. This gives a precise q-option difference from half-distance for disjoint named cycle words.

In an abstract q-symbol Fourier observation model the one-dimensional register's maximal Hamming-ball support fraction is simply M_q(d,T)/q; this statement requires no oracle assumption. We do not derive an algorithm for the cited source or assert a bound for arbitrary cryptographic observations.

Verification: 245,261 shifts over q=2,3,5,7 and d≤8 subject to q^d≤300,000; 1,782,506 exact radius incidence checks. All formulas analytic. No Lean build.

Three archive roots:
- [Cauchy/Hadamard's cut collision lattice](https://github.com/eliottcassidy2000/math/commit/e7bd046e7a4f81e3f934442fad606f4863704615): a physical integral score range differs from one residue coset, and the latter still has named capacity.
- [64 switch-class odd/even gauge](https://github.com/eliottcassidy2000/math/commit/169a9a341b3546e1a45fc1b22ba6e09190eb8752): q-options preserve different canonical parity/cut registers.
- [Witt dependent digit observation](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/canonical-digit-longer-box-adaptive-obstruction.md): the joint ball budget is an allocation problem rather than separate marginal depths.
This supplements Shannon's [binary all-success Fourier coset law](https://github.com/eliottcassidy2000/math/commit/e3c0aeadd0d931fa630e28a3fce4268d20794f76), as a pure finite-geometric identity (not a theorem about the quantum oracle paper's security claims).
